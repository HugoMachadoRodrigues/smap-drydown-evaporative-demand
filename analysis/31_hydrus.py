"""Can tillage make the top 5 cm dry faster while the profile drains slower? HYDRUS-1D scenarios.

Reconciles the two observations: SMAP (0-5 cm) dries ~7% faster over cropland in the first days after rain, while
the station-based expectation from Ap compaction was ~5% slower profile drainage (0.95). HYDRUS-1D 4.08 (Phydrus
Fortran source, compiled with gfortran), driven through phydrus.

Column 150 cm, 0.5 cm nodes (301), free drainage at the bottom, atmospheric top boundary with ponding/runoff
(hCritS 0), hCritA 1e5 cm.
Layers: 0-20 cm (Ap), 20-28 cm (plough-pan position), 28-150 cm (subsoil). van Genuchten-Mualem parameters of the
native soil from Carsel & Parrish (1988): silt loam, loam, sandy loam.

Forcing (identical for all scenarios of one draw): 120 day spin-up with rain every 5 days (1.5-3.5 mm/d on average,
sampled: antecedent wetness), then a 25 mm rain
on day 120 (applied over the day), then 11 days without rain. Daily potential ET (PET) split by canopy cover (Beer's
law, extinction 0.463): Ep = PET exp(-0.463 LAI) * mulch, Tp = PET (1 - exp(-0.463 LAI)); HYDRUS distributes both over
the day (lDailyVar). Feddes root water uptake (phydrus defaults). Outputs at 06:00 (SMAP AM overpass).

Scenarios (spring: PET 3-5 mm/d; summer: 5-7 mm/d):
  G   grass: native soil, LAI 1-2.5 (spring) / 2-3.5 (summer), litter mulch 0.4-0.8 on Ep, roots 0-60 cm
  CT  conventional tillage, spring: tilled Ap + plough pan, bare (LAI 0-0.5, no residue)
  B   factorial control: native soil, bare (exposure only)
  H   factorial control: tilled Ap + pan, grass cover and litter (hydraulics only)
  NT  no-till, spring: slightly denser native-like surface, LAI 0-0.5, residue mulch 0.4-0.8 on Ep
  CS  crop, summer: reconsolidated Ap + pan, LAI 3-5, roots 0-100 cm
Ranges for the tillage changes (Strudley et al. 2008; Schwen et al. 2011; Alletto et al. 2015): freshly tilled Ap
theta_s x1.05-1.20, alpha x1.5-4, Ks x1.5-10, n x0.9-1.0; reconsolidated Ap theta_s x1.00-1.08, alpha x1-2, Ks x1-3;
plough pan theta_s x0.90-0.98, Ks x0.1-0.5; no-till surface theta_s x0.95-1.00, Ks x0.5-1.0.
Each draw samples all ranges (log-uniform for alpha and Ks); draw 0 is the central case.

Metrics from the 06:00 profiles after the rain (day 0 = first 06:00 after it), same loss function as SMAP:
  k = (theta_a - theta_b) / dt / (theta_mid - theta_w), theta_w = theta at -15000 cm of the scenario's top layer
  early: day 0-1; late: median of days 1-2 ... 4-5; layers 0-2.5 and 0-5 cm (L-band sensing depth) and 5-15 cm
  (station sensors); L_early = absolute loss day 0-1 (m3/m3). Deeper layers gain water from the wetting front in
  these days, so their k is not defined; instead Q30_10d and Q50_10d = downward flux at 30 and 50 cm over days
  0-10 (06:00 Darcy flux from NOD_INF, summed day by day: an approximation, the diurnal cycle at depth is small).
  k_02 and k_03: day 0 to day 2 / day 3, the spacing of SMAP's first drydown pair. Mulch and litter remove the
  shielded part of Ep without passing it to transpiration (less total ET under cover).
  plus cumulative evaporation, transpiration and bottom drainage over days 0-10, and the mass-balance error.
Ratios scenario / G within each draw (fluxes at depth Q: differences scenario - G, cm). Attribution: OLS of the log ratio CT/G on the standardized draw parameters.
Numerics: dt0 1e-4 d, dtMin 1e-7 d, dtMax 0.02 d, MaxIt 20, TolTh 1e-4, TolH 0.1 cm; failed runs are kept as NaN and counted.

Outputs: data/processed/hydrus_runs.csv, hydrus_ratios.csv
Run:     python analysis/31_hydrus.py [n_draws]
"""

from __future__ import annotations

import os
import re
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import phydrus as ps

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
EXE = str(DATA / "hydrus_src" / "source_code-main" / "hydrus")
RUNS = DATA / "hydrus_runs"
SOILS = {  # theta_r, theta_s, alpha (1/cm), n, Ks (cm/d), l   Carsel & Parrish (1988)
    "silt loam": (0.067, 0.45, 0.020, 1.41, 10.8, 0.5),
    "loam": (0.078, 0.43, 0.036, 1.56, 24.96, 0.5),
    "sandy loam": (0.065, 0.41, 0.075, 1.89, 106.1, 0.5),
}
SPIN, EVENT, AFTER = 120, 25.0, 11
FLUXZ = [30.0, 50.0]
SCEN = {"spring": ["G", "CT", "B", "H", "NT"], "summer": ["G", "CS"]}


def theta(h, p):
    tr, ts, a, n = p[:4]
    m = 1 - 1 / n
    return tr + (ts - tr) / (1 + (a * abs(h)) ** n) ** m


def draw(rng, central: bool) -> dict:
    u = (lambda a, b: (a + b) / 2) if central else (lambda a, b: rng.uniform(a, b))
    lu = (lambda a, b: np.sqrt(a * b)) if central else (lambda a, b: np.exp(rng.uniform(np.log(a), np.log(b))))
    return {"ap_ts": u(1.05, 1.20), "ap_a": lu(1.5, 4), "ap_ks": lu(1.5, 10), "ap_n": u(0.9, 1.0),
            "rc_ts": u(1.00, 1.08), "rc_a": lu(1, 2), "rc_ks": lu(1, 3),
            "pan_ts": u(0.90, 0.98), "pan_ks": lu(0.1, 0.5),
            "nt_ts": u(0.95, 1.00), "nt_ks": lu(0.5, 1.0), "mulch": u(0.4, 0.8), "litter": u(0.4, 0.8),
            "rain_spin": u(0.15, 0.35),
            "lai_g_spring": u(1.0, 2.5), "lai_g_summer": u(2.0, 3.5), "lai_c_spring": u(0.0, 0.5),
            "lai_c_summer": u(3.0, 5.0), "pet_spring": u(0.3, 0.5), "pet_summer": u(0.5, 0.7)}


def mat(p, ts=1.0, a=1.0, ks=1.0, n=1.0):
    tr, ts0, a0, n0, ks0, l = p
    return [tr, ts0 * ts, a0 * a, n0 * n, ks0 * ks, l]


def setup(scn: str, season: str, soil: str, q: dict):
    p = SOILS[soil]
    nat = mat(p)
    if scn in ("CT", "H"):
        layers = [mat(p, q["ap_ts"], q["ap_a"], q["ap_ks"], q["ap_n"]), mat(p, q["pan_ts"], 1, q["pan_ks"]), nat]
    elif scn == "CS":
        layers = [mat(p, q["rc_ts"], q["rc_a"], q["rc_ks"]), mat(p, q["pan_ts"], 1, q["pan_ks"]), nat]
    elif scn == "NT":
        layers = [mat(p, q["nt_ts"], 1, q["nt_ks"]), nat, nat]
    else:
        layers = [nat, nat, nat]
    grass_cover = scn in ("G", "H")
    lai = q[f"lai_g_{season}"] if grass_cover else q[f"lai_c_{season}"]
    mulch = q["mulch"] if scn == "NT" else (q["litter"] if grass_cover else 1.0)
    root_depth = 60 if grass_cover else (100 if scn == "CS" else 20)
    return layers, lai, mulch, root_depth, q[f"pet_{season}"]


def run(args):
    key, scn, season, soil, q = args
    layers, lai, mulch, root_depth, pet = setup(scn, season, soil, q)
    ws = RUNS / key
    shutil.rmtree(ws, ignore_errors=True)
    ml = ps.Model(exe_name=EXE, ws_name=str(ws), name="m", description=key, mass_units="-", time_unit="days",
                  length_unit="cm", print_screen=False)
    tmax = SPIN + AFTER
    prints = np.round(np.arange(SPIN + 0.25, tmax, 1.0), 2)
    ml.add_time_info(tinit=0, tmax=tmax, print_array=list(prints), dt=1e-4, dtmin=1e-7, dtmax=0.02)
    ml.add_waterflow(model=0, maxit=20, tolth=1e-4, tolh=0.1, linitw=False, top_bc=3, bot_bc=4, ha=1e-6, hb=1e4)
    m = ml.get_empty_material_df(n=3)
    m.loc[[1, 2, 3]] = layers
    ml.add_material(m)
    prof = ps.create_profile(0, [-20, -28, -150], dx=0.5, h=-300, mat=[1, 2, 3], lay=[1, 2, 3])
    depth = -prof.x.to_numpy(float)
    beta = np.where(depth <= root_depth, np.exp(-depth / (root_depth / 3)), 0.0)
    prof["Beta"] = np.round(beta / beta.max(), 5)
    ml.add_profile(prof)
    t = np.arange(1, tmax + 1, dtype=float)
    rain = np.where((t <= SPIN) & (t % 5 == 0), 5 * q["rain_spin"], 0.0); rain[t == SPIN] = EVENT / 10
    cov = np.exp(-0.463 * lai)
    atm = pd.DataFrame({"tAtm": t, "Prec": rain, "rSoil": pet * cov * mulch, "rRoot": pet * (1 - cov),
                        "hCritA": 1e5, "rB": 0.0, "hB": 0.0, "ht": 0.0, "tTop": 0.0, "tBot": 0.0, "Ampl": 0.0})
    atm.index = range(len(atm))
    F = dict(tatm=0.0, prec=0.0, rsoil=0.0, rroot=0.0, hcrita=1e5, rb=0.0, hb=0.0, ht=0.0, ttop=0.0, tbot=0.0, ampl=0.0)
    ml.add_atmospheric_bc(atm, ldailyvar=True, hcrits=0.0, **F)  # hCritS 0: ponding -> runoff
    ml.add_root_uptake(model=0, poptm=[-25, -25, -25])
    ml.write_input()
    ml.simulate()
    try:
        out = parse(ws, prints, layers[0]); out["failed"] = False
    except Exception:
        out = {"failed": True}
    out.update(key=key, scn=scn, season=season, soil=soil, lai=lai, mulch=mulch, pet=pet)
    shutil.rmtree(ws, ignore_errors=True)
    return out


def parse(ws: Path, prints, p) -> dict:
    txt = (ws / "NOD_INF.OUT").read_text().splitlines()
    prof = {}
    i = 0
    while i < len(txt):
        mt = re.match(r"\s*Time:\s*([-\d.Ee+]+)", txt[i])
        if mt:
            tt = round(float(mt.group(1)), 2)
            j = i + 1
            while not txt[j].strip().startswith("Node"):
                j += 1
            j += 1
            while not re.match(r"\s*\d", txt[j]):  # units line and blank lines
                j += 1
            rows = []
            while txt[j].strip() and not txt[j].strip().startswith("end"):
                f = txt[j].split()
                rows.append((float(f[1]), float(f[3]), float(f[6])))
                j += 1
            prof[tt] = np.array(rows)
            i = j
        i += 1
    tw = theta(-15000, p)
    lay = {"0_2.5": (0, 2.5), "0_5": (0, 5), "5_15": (5, 15)}
    out = {}
    for name, (a, b) in lay.items():
        th = []
        for tt in prints:
            z, w = prof[round(tt, 2)][:, 0], prof[round(tt, 2)][:, 1]
            sel = (-z >= a) & (-z <= b)
            th.append(np.trapezoid(w[sel], -z[sel]) / (b - a))
        th = np.array(th)
        ks = (th[:-1] - th[1:]) / ((th[:-1] + th[1:]) / 2 - tw).clip(min=0.005)
        out[f"theta0_{name}"] = th[0]
        out[f"k_early_{name}"] = ks[0]
        out[f"k_late_{name}"] = float(np.median(ks[1:5]))
        out[f"L_early_{name}"] = th[0] - th[1]
        for gap in (2, 3):  # SMAP revisits: the first pair usually spans 2-3 days
            mid = (th[0] + th[gap]) / 2
            out[f"k_0{gap}_{name}"] = (th[0] - th[gap]) / gap / max(mid - tw, 0.005)
    for zc in FLUXZ:  # downward flux at depth: 06:00 Darcy flux, integrated day by day over days 0-10 (cm)
        fl = []
        for tt in prints[:11]:
            x = prof[round(tt, 2)]
            fl.append(-x[np.argmin(np.abs(x[:, 0] + zc)), 2])
        out[f"Q{int(zc)}_10d"] = float(np.sum(fl[:10]))
    tl = tlevel(ws)
    a, b = tl.loc[(tl.Time - (SPIN + 0.25)).abs().idxmin()], tl.loc[(tl.Time - (SPIN + 10.25)).abs().idxmin()]
    out["E_10d"] = b["sum(Evap)"] - a["sum(Evap)"] if "sum(Evap)" in tl else np.nan
    out["T_10d"] = b["sum(vRoot)"] - a["sum(vRoot)"]
    out["D_10d"] = -(b["sum(vBot)"] - a["sum(vBot)"])
    bal = re.findall(r"WatBalR\s+\[%\]\s+([-\d.Ee+]+)", (ws / "BALANCE.OUT").read_text())
    out["watbal_pct"] = float(bal[-1]) if bal else np.nan
    return out


def tlevel(ws: Path) -> pd.DataFrame:
    lines = (ws / "T_LEVEL.OUT").read_text().splitlines()
    h = next(i for i, s in enumerate(lines) if s.strip().startswith("Time") and "rTop" in s)
    cols = lines[h].split()
    rows = []
    for s in lines[h + 2:]:
        if s.strip().startswith("end"):
            break
        f = s.split()
        if len(f) >= len(cols):
            try:
                rows.append([float(x) for x in f[:len(cols)]])
            except ValueError:
                continue
    return pd.DataFrame(rows, columns=cols)


def main() -> None:
    nd = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    RUNS.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261112)
    draws = [draw(rng, i == 0) for i in range(nd)]
    jobs = []
    for i, q in enumerate(draws):
        for soil in SOILS:
            for season, scns in SCEN.items():
                for s in scns:
                    jobs.append((f"d{i:03d}_{soil.replace(' ', '')}_{season}_{s}", s, season, soil, q))
    print(f"{len(jobs)} HYDRUS runs", flush=True)
    res = []
    with Pool(8) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs, chunksize=2)):
            res.append(r)
            if n % 100 == 0:
                print(f"   {n}/{len(jobs)}", flush=True)
    df = pd.DataFrame(res)
    df["draw"] = df.key.str.slice(1, 4).astype(int)
    df = df.merge(pd.DataFrame(draws).assign(draw=range(nd)), on="draw")
    df.to_csv(PROC / "hydrus_runs.csv", index=False, float_format="%.6g")
    print(f"failed runs: {int(df.failed.sum())} of {len(df)}", flush=True)
    met = [c for c in df if c.startswith(("k_", "L_", "E_", "T_", "D_", "Q"))]
    g = df[df.scn == "G"].set_index(["draw", "soil", "season"])[met]
    out = []
    for s in ("CT", "B", "H", "NT", "CS"):
        x = df[df.scn == s].set_index(["draw", "soil", "season"])[met]
        gg = g.reindex(x.index)
        r = x / gg
        qc = [c for c in met if c.startswith("Q")]  # fluxes at depth ~0 under grass: report crop - grass (cm)
        r[qc] = x[qc] - gg[qc]
        r = r.reset_index().assign(scn=s)
        out.append(r)
    rat = pd.concat(out)
    rat.to_csv(PROC / "hydrus_ratios.csv", index=False, float_format="%.5g")
    print("mass balance error (%):", df.watbal_pct.abs().describe().round(3).to_dict())
    cen = rat[rat.draw == 0].set_index(["scn", "soil"])[["k_early_0_5", "k_02_0_5", "k_03_0_5", "L_early_0_5",
                                                         "k_late_5_15", "Q30_10d", "Q50_10d", "E_10d"]]
    print("central case (ratio to grass):\n", cen.round(3).to_string())
    summ = rat.groupby(["scn", "soil"])[["k_early_0_2.5", "k_early_0_5", "k_02_0_5", "k_03_0_5", "L_early_0_5",
                                         "k_late_5_15", "Q30_10d", "Q50_10d"]].quantile(
        [0.05, 0.5, 0.95]).unstack()
    print("Monte Carlo 5/50/95%:\n", summ.round(3).to_string())
    # attribution: which uncertain inputs set the CT/G ratio of early 0-5 cm k?
    pr = ["ap_ts", "ap_a", "ap_ks", "ap_n", "pan_ts", "pan_ks", "litter", "lai_g_spring", "lai_c_spring", "rain_spin",
          "pet_spring"]  # only inputs that can affect CT / G in spring
    att = []
    for soil in SOILS:
        x = rat[(rat.scn == "CT") & (rat.soil == soil) & (rat.season == "spring")].merge(pd.DataFrame(draws).assign(draw=range(nd)), on="draw")
        x = x[np.isfinite(np.log(x.k_early_0_5))]
        Z = (x[pr] - x[pr].mean()) / x[pr].std().replace(0, 1)
        A = np.column_stack([np.ones(len(x)), Z.fillna(0)])
        bcoef = np.linalg.lstsq(A, np.log(x.k_early_0_5), rcond=None)[0]
        att += [{"soil": soil, "param": c, "dlogratio_per_sd": v} for c, v in zip(pr, bcoef[1:])]
    att = pd.DataFrame(att)
    att.to_csv(PROC / "hydrus_attribution.csv", index=False, float_format="%.4f")
    print(att.pivot(index="param", columns="soil", values="dlogratio_per_sd").round(3).to_string())


if __name__ == "__main__":
    main()
