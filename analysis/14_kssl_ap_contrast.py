"""Expected cultivation effect on near-surface air-filled porosity, from KSSL pedons of the Great Plains.

The KSSL lab tables carry no land-use field, but the surface horizon designation records tillage:
Ap = ploughed (cultivated now or in the past), A = never ploughed (grassland, rangeland). For every
KSSL pedon inside the EPA Level I Great Plains with lab data on its surface layer (top = 0), compare
Ap and A on the same lab variables as the station anchor (10): air-filled pores at 1/3 bar, bulk
density, organic carbon. Texture is controlled two ways:
    regression  y ~ Ap + sand + clay + sand^2 + clay^2 + sand*clay (OLS, bootstrap over pedons)
    matching    each Ap pedon to the nearest A pedon in (sand, clay), within 5% each and same
                soil order, with replacement; mean of the paired differences, bootstrap over pairs
The air-filled porosity change is then turned into the expected crop/grass k_wet ratio with the
station slope (ln k_wet per unit air-filled porosity), here recomputed from the measured values.
Air-filled porosity at 1/3 bar = 1 - BD/2.65 - theta_33 (volumetric), measured clod BD and water
retention only (the KSSL calculated column falls back on default densities).

Outputs: data/processed/kssl_ap_contrast.csv, $GEODERMA_DATA/kssl_greatplains_surface.csv (cache)
Run:     python analysis/14_kssl_ap_contrast.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("m10", HERE / "10_station_pedons.py")
m10 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m10)
ROOT = HERE.parent
PROC, DATA = m10.PROC, m10.DATA
rng = np.random.default_rng(20261111)


def surface_layers() -> pd.DataFrame:
    cache = DATA / "kssl_greatplains_surface.csv"
    if cache.exists():
        return pd.read_csv(cache)
    parts = []
    for lat0 in range(25, 50, 5):  # split the box to keep SDA responses small
        parts.append(m10.sda(f"""
        SELECT n.pedon_key, n.latitude_decimal_degrees AS lat, n.longitude_decimal_degrees AS lon,
               n.site_obsdate, n.corr_taxorder, n.samp_taxorder,
               l.hzn_top, l.hzn_bot, l.hzn_desgn,
               p.sand_total, p.clay_total, p.bulk_density_third_bar, p.water_retention_third_bar,
               c.organic_carbon_walkley_black, c.total_carbon_ncs, c.caco3_lt_2_mm, c.estimated_organic_carbon,
               k.pores_drained_third_bar_ws, k.bulk_density_3rd_bar_for_calc
        FROM lab_combine_nasis_ncss n
        JOIN lab_layer l ON l.pedon_key = n.pedon_key
        LEFT JOIN lab_physical_properties p ON p.labsampnum = l.labsampnum
        LEFT JOIN lab_chemical_properties c ON c.labsampnum = l.labsampnum
        LEFT JOIN lab_calculations_including_estimates_and_default_values k ON k.labsampnum = l.labsampnum
        WHERE l.hzn_top = 0
          AND n.latitude_decimal_degrees BETWEEN {lat0} AND {lat0 + 5}
          AND n.longitude_decimal_degrees BETWEEN -115 AND -90"""))
        print(f"   lat {lat0}-{lat0 + 5}: {len(parts[-1])} surface layers", flush=True)
    d = pd.concat(parts, ignore_index=True)
    d.to_csv(cache, index=False)
    return d


def station_air() -> pd.DataFrame:
    """Station k_wet with the measured surface-layer air-filled porosity and horizon (Ap/A) of 10."""
    lay = pd.read_csv(DATA / "kssl_scan_layers.csv", dtype={"pedon_key": str})
    num = lay.columns.drop(["pedon_key", "labsampnum", "hzn_desgn"])
    lay[num] = lay[num].apply(pd.to_numeric, errors="coerce")
    lay = lay[lay["hzn_top"] < 10].sort_values(["pedon_key", "hzn_top"]).drop_duplicates("pedon_key")
    bd = lay["bulk_density_third_bar"]
    lay["air"] = 1 - bd / 2.65 - lay["water_retention_third_bar"] * bd / 100
    lay["ap"] = lay["hzn_desgn"].str.match(r"^\d*Ap").astype(int)
    st = pd.read_csv(PROC / "station_loss_function.csv", dtype={"pedon": str})
    st = st.merge(lay[["pedon_key", "air", "ap"]], left_on="pedon", right_on="pedon_key")
    return st.dropna(subset=["air", "k_wet_all"])


def main() -> None:
    d = surface_layers()
    num = d.columns.drop(["pedon_key", "site_obsdate", "corr_taxorder", "samp_taxorder", "hzn_desgn"])
    d[num] = d[num].apply(pd.to_numeric, errors="coerce")
    eco = gpd.read_file(ROOT / "data" / "raw" / "ecoregions" / "us_eco_l3.shp")
    gp = eco[eco["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(4326).union_all()
    pts = gpd.GeoSeries(gpd.points_from_xy(d["lon"], d["lat"]), crs=4326)
    d = d[pts.within(gp).to_numpy()].copy()
    hz = d["hzn_desgn"].fillna("").str.strip()
    d["ap"] = np.select([hz.str.match(r"^\d*Ap"), hz.str.match(r"^\d*A(?![a-z]*p)")], [1, 0], -1)
    d = d[d["ap"] >= 0].drop_duplicates("pedon_key")
    # measured values only: the calculated table fills a missing bulk density with a default,
    # which inflates the air-filled porosity of Ap layers (tested 2026-11-11)
    d["bd"] = d["bulk_density_third_bar"]
    d["air"] = 1 - d["bd"] / 2.65 - d["water_retention_third_bar"] * d["bd"] / 100
    oc = d["organic_carbon_walkley_black"].fillna(d["estimated_organic_carbon"])
    d["oc"] = oc.fillna(d["total_carbon_ncs"].where(d["caco3_lt_2_mm"].fillna(0) < 1))
    d["order"] = d["corr_taxorder"].fillna(d["samp_taxorder"]).str.lower()
    d["year"] = pd.to_datetime(d["site_obsdate"], format="mixed", errors="coerce").dt.year
    d = d.dropna(subset=["sand_total", "clay_total"])
    print(f"Great Plains surface layers: Ap {int((d.ap == 1).sum())}, A {int((d.ap == 0).sum())}; "
          f"with air-filled pores: Ap {int(((d.ap == 1) & d.air.notna()).sum())}, "
          f"A {int(((d.ap == 0) & d.air.notna()).sum())}")
    print(d.groupby("ap")[["sand_total", "clay_total", "air", "bd", "oc", "hzn_bot", "year"]].median().round(3))

    # station slope (same as 10): ln k_wet per unit air-filled porosity
    st = station_air()
    slope = np.polyfit(st["air"], np.log(st["k_wet_all"]), 1)[0]
    slopes = []
    for _ in range(2000):
        s = st.sample(len(st), replace=True, random_state=int(rng.integers(1 << 31)))
        slopes.append(np.polyfit(s["air"], np.log(s["k_wet_all"]), 1)[0])
    slopes = np.array(slopes)
    # direct check at the stations: k_wet under Ap versus A surface horizons
    ka, kp = st.loc[st.ap == 0, "k_wet_all"], st.loc[st.ap == 1, "k_wet_all"]
    bs = [np.median(rng.choice(kp, kp.size)) / np.median(rng.choice(ka, ka.size)) for _ in range(2000)]
    print(f"stations: k_wet median Ap {kp.median():.4f} (n {kp.size}) vs A {ka.median():.4f} (n {ka.size}); "
          f"ratio {kp.median() / ka.median():.3f} ({np.percentile(bs, 2.5):.3f}-{np.percentile(bs, 97.5):.3f}); "
          f"air Ap {st.loc[st.ap == 1, 'air'].median():.3f} vs A {st.loc[st.ap == 0, 'air'].median():.3f}")

    recs = []
    for y in ["air", "bd", "oc"]:
        x = d.dropna(subset=[y])
        s, c = x["sand_total"] / 100, x["clay_total"] / 100
        X = np.column_stack([np.ones(len(x)), x["ap"], s, c, s ** 2, c ** 2, s * c])
        Y = x[y].to_numpy()
        beta = np.linalg.lstsq(X, Y, rcond=None)[0][1]
        bs = []
        for _ in range(1000):
            ii = rng.integers(0, len(x), len(x))
            bs.append(np.linalg.lstsq(X[ii], Y[ii], rcond=None)[0][1])
        recs.append({"variable": y, "method": "regression", "n_ap": int(x.ap.sum()), "n_a": int((x.ap == 0).sum()),
                     "ap_minus_a": beta, "ci_lo": np.percentile(bs, 2.5), "ci_hi": np.percentile(bs, 97.5)})
        # texture matching within soil order
        a = x[x.ap == 0]; diffs = []
        for r in x[x.ap == 1].itertuples():
            cand = a[(a["order"] == r.order) & ((a["sand_total"] - r.sand_total).abs() <= 5)
                     & ((a["clay_total"] - r.clay_total).abs() <= 5)]
            if cand.empty:
                continue
            dist = np.hypot(cand["sand_total"] - r.sand_total, cand["clay_total"] - r.clay_total)
            diffs.append(getattr(r, y) - cand.loc[dist.idxmin(), y])
        diffs = np.array(diffs)
        bs = [rng.choice(diffs, diffs.size).mean() for _ in range(2000)] if diffs.size else [np.nan]
        recs.append({"variable": y, "method": "matched", "n_ap": int(diffs.size), "n_a": np.nan,
                     "ap_minus_a": diffs.mean() if diffs.size else np.nan,
                     "ci_lo": np.percentile(bs, 2.5), "ci_hi": np.percentile(bs, 97.5)})
    res = pd.DataFrame(recs)
    for r in res[res.variable == "air"].itertuples():
        # expected crop/grass k_wet ratio = exp(slope * delta_air); delta_air < 0 under cultivation
        draws = np.exp(rng.choice(slopes, 4000) * rng.normal(r.ap_minus_a, (r.ci_hi - r.ci_lo) / 3.92, 4000))
        res.loc[r.Index, ["k_wet_ratio", "k_ratio_lo", "k_ratio_hi"]] = \
            [np.exp(slope * r.ap_minus_a), *np.percentile(draws, [2.5, 97.5])]
    res.to_csv(PROC / "kssl_ap_contrast.csv", index=False, float_format="%.4f")
    print(f"\nstation slope {slope:.2f} (95% CI {np.percentile(slopes, 2.5):.2f} to {np.percentile(slopes, 97.5):.2f})")
    print(res.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
