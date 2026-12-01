"""HYDRUS-1D scenarios, revised after the pre-submission review: does seasonal soil exposure make the top 5 cm lose
wet-stage water faster, and how does that compare with the structural (compaction) counterfactual of the pedons?

Same column, soils, numerics and forcing as 31 (150 cm, 0.5 cm nodes, Carsel & Parrish silt loam / loam / sandy loam,
120 d spin-up with rain every 5 d, a 25 mm event on day 120, 11 d of drying, Beer's-law split of PET, Feddes uptake,
runoff when ponded). Changes:

Scenarios (all parameters of one draw shared; ranges in draw()):
  spring  G    grass: native soil, LAI 1-2.5, litter (Ep x 0.4-0.8), roots 0-60 cm
          B0   strictly bare native soil: LAI 0, no transpiration, no residue          (exposure only)
          Bs   sparse cover native soil: LAI 0-0.5, roots 0-20 cm (the "bare" of 31)
          H    freshly tilled Ap + plough pan under grass cover                          (loosened hydraulics only)
          Hc   compacted Ap (pedon counterfactual: theta_s x0.88-0.96, alpha x0.5-1, Ks x0.2-0.8) + pan,
               under grass cover                                                         (compaction only)
          CT0  freshly tilled Ap + pan, strictly bare                                   (tillage + exposure)
          Bc   compacted Ap + pan, strictly bare                                        (compaction + exposure)
          NT   no-till surface, LAI 0-0.5, residue mulch (Ep x 0.4-0.8)
  summer  G    grass LAI 2-3.5;   CS  row crop under closed canopy, LAI 3-5, roots 0-100 cm, reconsolidated Ap + pan
  autumn  G    grass LAI 1-2.5 (senescing), litter;
          SB   winter-grain stubble after harvest: reconsolidated Ap + pan, LAI 0, standing stubble (Ep x 0.5-0.9)
          SBt  stubble field after a post-harvest tillage pass: freshly tilled Ap + pan, LAI 0, Ep x 0.85-1.0
Antecedent history:
  realistic   the spin-up uses each scenario's own cover (a bare field reaches the event wetter: no transpiration)
  controlled  the spin-up uses grass cover, litter and roots for every scenario; the cover changes on the event day
              (isolates the post-rain effect of exposure from the antecedent-wetness effect)

Metrics, 0-5 cm (L-band sensing depth), from 06:00 profiles (SMAP AM overpass):
  k_wet    SMAP-comparable wet-stage loss rate: theta_w and theta_p95 from the 06:00 series of days 30-131 of the run
           (1st percentile - 0.005 and 95th percentile, as for a SMAP cell); median k over the post-event daily pairs
           with relative mid-point wetness > 0.7; k_wet2 the same with 2-day pairs (0-2, 2-4, ...)
  k_01     day 0-1 k;  L_01 absolute loss day 0-1 (mm over 0-5 cm)
  balance  over days 0-1, 0-3 and 0-10 (mm): storage change, surface evaporation (T_LEVEL), flux through 5 cm
           (observation node at 5 cm, every time step, integrated) and root uptake from 0-5 cm (by difference)
  Q30/Q50  downward flux at 30 and 50 cm over days 0-10 (observation nodes; cm), AFP33 of the top layer.
Ratios/differences to G of the same draw, soil, season and history. draw 0 = central parameter set.

Outputs: data/processed/hydrus_rev_runs.csv, hydrus_rev_contrasts.csv, hydrus_rev_summary.csv, hydrus_rev_daily_theta05.npz
Run:     python analysis/36_hydrus_revision.py [n_draws]
"""

from __future__ import annotations

import importlib.util
import re
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import phydrus as ps

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("m31", HERE / "31_hydrus.py")
m31 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m31)
PROC, DATA, EXE, SOILS, theta, mat, tlevel = m31.PROC, m31.DATA, m31.EXE, m31.SOILS, m31.theta, m31.mat, m31.tlevel
RUNS = DATA / "hydrus_rev_runs"
SPIN, EVENT, AFTER = 120, 25.0, 11
SCEN = {"spring": ["G", "B0", "Bs", "H", "Hc", "CT0", "Bc", "NT"], "summer": ["G", "CS"], "autumn": ["G", "SB", "SBt"]}
CONTROLLED = {"spring": ["B0", "Bs", "H", "Hc", "CT0", "Bc", "NT"], "autumn": ["SB", "SBt"]}
GRASSY = {"G", "H", "Hc"}


def draw(rng, central: bool) -> dict:
    u = (lambda a, b: (a + b) / 2) if central else (lambda a, b: rng.uniform(a, b))
    lu = (lambda a, b: np.sqrt(a * b)) if central else (lambda a, b: np.exp(rng.uniform(np.log(a), np.log(b))))
    return {"ap_ts": u(1.05, 1.20), "ap_a": lu(1.5, 4), "ap_ks": lu(1.5, 10), "ap_n": u(0.9, 1.0),
            "rc_ts": u(1.00, 1.08), "rc_a": lu(1, 2), "rc_ks": lu(1, 3),
            "cp_ts": u(0.88, 0.96), "cp_a": lu(0.5, 1.0), "cp_ks": lu(0.2, 0.8),
            "pan_ts": u(0.90, 0.98), "pan_ks": lu(0.1, 0.5),
            "nt_ts": u(0.95, 1.00), "nt_ks": lu(0.5, 1.0), "mulch": u(0.4, 0.8), "litter": u(0.4, 0.8),
            "stubble": u(0.5, 0.9), "stubble_t": u(0.85, 1.0),
            "rain_spin": u(0.15, 0.35), "lai_g_spring": u(1.0, 2.5), "lai_g_summer": u(2.0, 3.5),
            "lai_g_autumn": u(1.0, 2.5), "lai_sparse": u(0.0, 0.5), "lai_c_summer": u(3.0, 5.0),
            "pet_spring": u(0.3, 0.5), "pet_summer": u(0.5, 0.7), "pet_autumn": u(0.3, 0.5)}


def cover(scn, season, q):
    """(layers spec key, LAI, Ep multiplier, root depth cm or None)"""
    if scn == "G":
        return "nat", q[f"lai_g_{season}"], q["litter"], 60
    return {"B0": ("nat", 0.0, 1.0, None), "Bs": ("nat", q["lai_sparse"], 1.0, 20),
            "H": ("till", q["lai_g_spring"], q["litter"], 60), "Hc": ("comp", q["lai_g_spring"], q["litter"], 60),
            "CT0": ("till", 0.0, 1.0, None), "Bc": ("comp", 0.0, 1.0, None),
            "NT": ("nt", q["lai_sparse"], q["mulch"], 20),
            "CS": ("recon", q["lai_c_summer"], 1.0, 100),
            "SB": ("recon", 0.0, q["stubble"], None), "SBt": ("till", 0.0, q["stubble_t"], None)}[scn]


def layers_for(key, p, q):
    nat = mat(p)
    pan = mat(p, q["pan_ts"], 1, q["pan_ks"])
    return {"nat": [nat, nat, nat],
            "till": [mat(p, q["ap_ts"], q["ap_a"], q["ap_ks"], q["ap_n"]), pan, nat],
            "comp": [mat(p, q["cp_ts"], q["cp_a"], q["cp_ks"]), pan, nat],
            "recon": [mat(p, q["rc_ts"], q["rc_a"], q["rc_ks"]), pan, nat],
            "nt": [mat(p, q["nt_ts"], 1, q["nt_ks"]), nat, nat]}[key]


def run(args):
    key, scn, season, soil, hist, q = args
    p = SOILS[soil]
    lkey, lai, ep_mult, rdepth = cover(scn, season, q)
    layers = layers_for(lkey, p, q)
    pet = q[f"pet_{season}"]
    g_lai, g_mult = q[f"lai_g_{season}"], q["litter"]
    beta_depth = 60 if hist == "controlled" else (rdepth or 20)
    ws = RUNS / key
    shutil.rmtree(ws, ignore_errors=True)
    ml = ps.Model(exe_name=EXE, ws_name=str(ws), name="m", description=key, mass_units="-", time_unit="days",
                  length_unit="cm", print_screen=False)
    tmax = SPIN + AFTER
    prints = np.round(np.r_[np.arange(30.25, SPIN, 1.0), np.arange(SPIN + 0.25, tmax - 0.5, 0.125)], 3)
    ml.add_time_info(tinit=0, tmax=tmax, print_array=list(prints), dt=1e-4, dtmin=1e-7, dtmax=0.02)
    ml.add_waterflow(model=0, maxit=20, tolth=1e-4, tolh=0.1, linitw=False, top_bc=3, bot_bc=4, ha=1e-6, hb=1e4)
    m = ml.get_empty_material_df(n=3)
    m.loc[[1, 2, 3]] = layers
    ml.add_material(m)
    prof = ps.create_profile(0, [-20, -28, -150], dx=0.5, h=-300, mat=[1, 2, 3], lay=[1, 2, 3])
    depth = -prof.x.to_numpy(float)
    beta = np.where(depth <= beta_depth, np.exp(-depth / (beta_depth / 3)), 0.0)
    prof["Beta"] = np.round(beta / beta.max(), 5)
    ml.add_profile(prof)
    t = np.arange(1, tmax + 1, dtype=float)
    rain = np.where((t <= SPIN) & (t % 5 == 0), 5 * q["rain_spin"], 0.0); rain[t == SPIN] = EVENT / 10
    spin = t <= SPIN
    lai_t = np.where(spin & (hist == "controlled"), g_lai, lai)
    mult_t = np.where(spin & (hist == "controlled"), g_mult, ep_mult)
    cov = np.exp(-0.463 * lai_t)
    rroot = pet * (1 - cov)
    if rdepth is None:
        rroot = np.where(spin & (hist == "controlled"), rroot, 0.0)
    atm = pd.DataFrame({"tAtm": t, "Prec": rain, "rSoil": pet * cov * mult_t, "rRoot": rroot,
                        "hCritA": 1e5, "rB": 0.0, "hB": 0.0, "ht": 0.0, "tTop": 0.0, "tBot": 0.0, "Ampl": 0.0})
    atm.index = range(len(atm))
    F = dict(tatm=0.0, prec=0.0, rsoil=0.0, rroot=0.0, hcrita=1e5, rb=0.0, hb=0.0, ht=0.0, ttop=0.0, tbot=0.0, ampl=0.0)
    ml.add_atmospheric_bc(atm, ldailyvar=True, hcrits=0.0, **F)
    ml.add_root_uptake(model=0, poptm=[-25, -25, -25])
    ml.write_input()
    ml.simulate()
    try:
        out = parse(ws, prints, layers[0]); out["failed"] = False
    except Exception as e:  # noqa: BLE001
        out = {"failed": True, "err": str(e)[:80]}
    out.update(key=key, scn=scn, season=season, soil=soil, hist=hist, lai=lai, ep_mult=ep_mult, pet=pet,
               afp33_top=layers[0][1] - theta(-330, layers[0]), afp33_nat=p[1] - theta(-330, p))
    shutil.rmtree(ws, ignore_errors=True)
    return out


def nod_inf(ws):
    txt = (ws / "NOD_INF.OUT").read_text().splitlines()
    prof, i = {}, 0
    while i < len(txt):
        mt = re.match(r"\s*Time:\s*([-\d.Ee+]+)", txt[i])
        if mt:
            tt = round(float(mt.group(1)), 3)
            j = i + 1
            while not txt[j].strip().startswith("Node"):
                j += 1
            j += 1
            while not re.match(r"\s*\d", txt[j]):
                j += 1
            rows = []
            while txt[j].strip() and not txt[j].strip().startswith("end"):
                f = txt[j].split(); rows.append((float(f[1]), float(f[3]), float(f[6]), float(f[7]))); j += 1
            prof[tt] = np.array(rows); i = j
        i += 1
    return prof


def layer_mean(x, a, b):
    sel = (-x[:, 0] >= a) & (-x[:, 0] <= b)
    return np.trapezoid(x[sel, 1], -x[sel, 0]) / (b - a)


def node_at(x, zc, col):
    return x[np.argmin(np.abs(x[:, 0] + zc)), col]


def parse(ws: Path, prints, ptop) -> dict:
    prof = nod_inf(ws)
    times = np.array(sorted(prof))
    th_all = np.array([layer_mean(prof[t], 0, 5) for t in times])
    daily = np.isclose((times - 0.25) % 1, 0)
    td, th = times[daily], th_all[daily]
    thw, thp = np.percentile(th, 1) - 0.005, np.percentile(th, 95)
    rel = lambda v: (v - thw) / (thp - thw)
    post = td > SPIN
    tp = th[post]
    out = {"theta_w": thw, "theta_p95": thp, "theta_day0": tp[0], "rel_day0": rel(tp[0])}
    pre = td < SPIN
    thw0, thp0 = np.percentile(th[pre], 1) - 0.005, np.percentile(th[pre], 95)
    rel0 = lambda v: (v - thw0) / (thp0 - thw0)
    out.update(theta_w_pre=thw0, theta_p95_pre=thp0, rel_pre_day0=rel0(tp[0]))
    kp = [(tp[a] - tp[a + 1]) / max((tp[a] + tp[a + 1]) / 2 - thw0, 0.005) for a in range(len(tp) - 1)]
    kpw = [kp[a] for a in range(len(kp)) if rel0((tp[a] + tp[a + 1]) / 2) > 0.7 and kp[a] > 0]
    out["k_post"] = float(np.median(kpw)) if kpw else np.nan
    out["n_k_post"] = len(kpw)
    out["k_post03"] = float(np.mean(kp[:3]))
    out["th_daily"] = th.astype(np.float32)

    def kwet(series, gap, rain_free):
        ks = []
        for a in range(0, len(series) - gap, gap):
            mid = (series[a] + series[a + gap]) / 2
            if rain_free[a] and rel(mid) > 0.7 and series[a + gap] < series[a]:
                ks.append((series[a] - series[a + gap]) / gap / max(mid - thw, 0.005))
        return ks

    for gap, nm in ((1, "k_wet"), (2, "k_wet2")):
        ks = kwet(tp, gap, np.ones(len(tp), bool))
        out[nm] = float(np.median(ks)) if ks else np.nan
        out[f"n_{nm}"] = len(ks)
    # all rain-free wet-stage daily pairs of the run (spin-up drydowns + the event): many events, as for a SMAP cell
    day = np.floor(td).astype(int)  # pair a->a+1 spans day index day+1 (rain of day t falls in (t-1, t])
    rf = np.r_[[(d + 1) % 5 != 0 and d + 1 != SPIN for d in day[:-1]], False]
    ks = kwet(th, 1, rf)
    out["k_wet_all"] = float(np.median(ks)) if ks else np.nan
    out["n_k_wet_all"] = len(ks)
    out["k_01"] = (tp[0] - tp[1]) / max((tp[0] + tp[1]) / 2 - thw, 0.005)
    out["L_01"] = (tp[0] - tp[1]) * 50  # mm over 0-5 cm
    tl = tlevel(ws)
    tf = times[times >= SPIN + 0.25]
    q5 = np.array([-node_at(prof[t], 5.0, 2) for t in tf])  # downward positive, cm/d
    rwu = np.array([np.trapezoid(prof[t][(-prof[t][:, 0]) <= 5, 3], -prof[t][(-prof[t][:, 0]) <= 5, 0]) for t in tf])
    t0 = SPIN + 0.25
    for d in (1, 3, 10):
        t1 = t0 + d
        s_ = (tf >= t0) & (tf <= t1 + 1e-6)
        dS = (layer_mean(prof[min(prof, key=lambda t: abs(t - t1))], 0, 5) - tp[0]) * 50
        E = (np.interp(t1, tl.Time, tl["sum(Evap)"]) - np.interp(t0, tl.Time, tl["sum(Evap)"])) * 10
        out[f"dS_{d}d"], out[f"E_{d}d"] = dS, E
        out[f"q5_{d}d"] = np.trapezoid(q5[s_], tf[s_]) * 10
        out[f"RWU5_{d}d"] = np.trapezoid(rwu[s_], tf[s_]) * 10
        out[f"closure_{d}d"] = dS + E + out[f"q5_{d}d"] + out[f"RWU5_{d}d"]
    s_ = (tf >= t0) & (tf <= t0 + 10 + 1e-6)
    for zc in (30.0, 50.0):
        out[f"Q{int(zc)}_10d"] = np.trapezoid([-node_at(prof[t], zc, 2) for t in tf[s_]], tf[s_])
    out["T_10d"] = np.interp(t0 + 10, tl.Time, tl["sum(vRoot)"]) - np.interp(t0, tl.Time, tl["sum(vRoot)"])
    out["runoff_event"] = (np.interp(t0, tl.Time, tl["sum(RunOff)"]) - np.interp(SPIN - 1, tl.Time, tl["sum(RunOff)"])) if "sum(RunOff)" in tl else np.nan
    bal = re.findall(r"WatBalR\s+\[%\]\s+([-\d.Ee+]+)", (ws / "BALANCE.OUT").read_text())
    out["watbal_pct"] = float(bal[-1]) if bal else np.nan
    return out


def contrasts(df):
    ratio_m = ["k_wet_all", "k_post", "k_post03", "k_wet", "k_wet2", "k_01", "L_01"]
    diff_m = [c for c in df if re.match(r"(dS|E|q5|RWU5|closure)_\d+d|Q\d+_10d|rel_day0|theta_day0", c)]
    key = ["draw", "soil", "season"]
    g = df[(df.scn == "G") & (df["hist"] == "realistic")].set_index(key)
    out = []
    for (scn, hist), x in df[df.scn != "G"].groupby(["scn", "hist"]):
        x = x.set_index(key); gg = g.reindex(x.index)
        r = pd.concat([np.log(x[ratio_m] / gg[ratio_m]).add_prefix("lr_"), (x[diff_m] - gg[diff_m]).add_prefix("d_")], axis=1)
        out.append(r.reset_index().assign(scn=scn, hist=hist))
    return pd.concat(out)


def summarize(c):
    rows = []
    for (season, scn, hist, soil), x in c.groupby(["season", "scn", "hist", "soil"]):
        cen = x[x.draw == 0]; mc = x[x.draw > 0]
        for col in [k for k in x if k.startswith(("lr_", "d_"))]:
            v = mc[col].dropna()
            if v.empty:
                continue
            tr = np.exp if col.startswith("lr_") else (lambda a: a)
            c0 = float(cen[col].iloc[0]) if len(cen) and np.isfinite(cen[col].iloc[0]) else np.nan
            rows.append({"season": season, "scn": scn, "hist": hist, "soil": soil, "metric": col[3:] if col.startswith("lr_") else col[2:],
                         "kind": "ratio" if col.startswith("lr_") else "diff", "central": tr(c0),
                         "central_pct": float((v < c0).mean()) if np.isfinite(c0) else np.nan,
                         "p05": tr(v.quantile(.05)), "median": tr(v.median()), "p95": tr(v.quantile(.95)),
                         "share_pos": float((v > 0).mean()), "n": len(v)})
    return pd.DataFrame(rows)


def main() -> None:
    nd = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    RUNS.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261113)
    draws = [draw(rng, i == 0) for i in range(nd)]
    jobs = []
    for i, q in enumerate(draws):
        for soil in SOILS:
            for season, scns in SCEN.items():
                for s in scns:
                    jobs.append((f"d{i:03d}_{soil.replace(' ', '')}_{season}_{s}_r", s, season, soil, "realistic", q))
            for season, scns in CONTROLLED.items():
                for s in scns:
                    jobs.append((f"d{i:03d}_{soil.replace(' ', '')}_{season}_{s}_c", s, season, soil, "controlled", q))
    print(f"{len(jobs)} HYDRUS runs", flush=True)
    res = []
    with Pool(9) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs, chunksize=2)):
            res.append(r)
            if n % 200 == 0:
                print(f"   {n}/{len(jobs)}", flush=True)
    series = {r["key"]: r.pop("th_daily") for r in res if "th_daily" in r}
    np.savez_compressed(PROC / "hydrus_rev_daily_theta05.npz", **series)  # 06:00 0-5 cm theta, days 30-130
    df = pd.DataFrame(res)
    df["draw"] = df.key.str.slice(1, 4).astype(int)
    df = df.merge(pd.DataFrame(draws).assign(draw=range(nd)), on="draw")
    df.to_csv(PROC / "hydrus_rev_runs.csv", index=False, float_format="%.6g")
    print(f"failed runs: {int(df.failed.sum())} of {len(df)}; |mass balance error| max {df.watbal_pct.abs().max():.3f}%", flush=True)
    c = contrasts(df[~df.failed])
    c.to_csv(PROC / "hydrus_rev_contrasts.csv", index=False, float_format="%.5g")
    s = summarize(c)
    s.to_csv(PROC / "hydrus_rev_summary.csv", index=False, float_format="%.7g")
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(s[s.metric.isin(["k_wet_all", "k_post", "k_post03", "k_wet", "k_wet2", "L_01", "E_3d", "RWU5_3d", "q5_3d", "rel_day0"])].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
