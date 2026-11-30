"""Station anchor with enough power: all CONUS SCAN stations with a KSSL pedon, climate controlled.

The Great Plains anchor (10, 14, 16) has 29 stations with measured surface-layer data; once
precipitation and VPD are controlled, its partial correlation (0.26) needs ~116 stations for 80%
power. SCAN has 162 stations with a numeric KSSL pedon code in CONUS, 135 with measured clod bulk
density and 1/3-bar water retention at the surface. Same rules as 10: 2 in (5 cm) soil moisture,
thawed days, 2015-2026; k_wet and k_dry from m10.station_k; surface layer = shallowest layer
starting above 10 cm; air-filled porosity at 1/3 bar = 1 - BD/2.65 - theta_33 (measured only).
Climate: PRISM 4 km annual means 2016-2024 (ppt, tmean, vpdmax; the grids of 07) at each station.

Tests (n = stations with k_wet and measured soil):
    partial Spearman of k_wet with air-filled porosity, Ap, sand, OC given ppt, vpdmax, tmean
    OLS ln k_wet ~ air + ppt + vpdmax + tmean (bootstrap over stations), and the expected
        crop/grass ratio for the Great Plains KSSL change in air-filled porosity (-0.046, 14)
    the same with sand and clay added (structural effect at fixed texture: the main estimate)
    the same restricted to the Great Plains and outside it (does the slope transfer?)
    k_dry as a control stage

Outputs: $GEODERMA_DATA/stations/scan/*.json (cache), data/processed/scan_national_anchor.csv,
         scan_national_stations.csv
Run:     python analysis/17_scan_national_anchor.py
"""

from __future__ import annotations

import importlib.util
import json
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import requests

HERE = Path(__file__).parent


def load(name, f):
    spec = importlib.util.spec_from_file_location(name, HERE / f)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


m06 = load("m06", "06_station_drydowns.py")
m10 = load("m10", "10_station_pedons.py")
PROC, DATA = m10.PROC, m10.DATA
AWDB = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1"
UA = {"User-Agent": "geoderma-cultivation-signature research script"}
D_AIR = -0.046  # KSSL Great Plains Ap - A (14)
rng = np.random.default_rng(20261111)


def stations() -> pd.DataFrame:
    js = requests.get(f"{AWDB}/stations", params={"stationTriplets": "*:*:SCAN"}, headers=UA, timeout=120).json()
    df = pd.DataFrame(js)
    df = df[df["pedonCode"].astype(str).str.isdigit() & ~df["stateCode"].isin(["AK", "HI", "PR", "VI"])]
    return df.rename(columns={"stationTriplet": "id", "latitude": "lat", "longitude": "lon", "pedonCode": "pedon"})


def download(triplet: str) -> None:
    p = DATA / "stations" / "scan" / f"{triplet.replace(':', '_')}.json"
    if p.exists():
        return
    for a in range(4):
        try:
            r = requests.get(f"{AWDB}/data", headers=UA, timeout=300,
                             params={"stationTriplets": triplet, "elements": "SMS:*,STO:*,PRCP", "duration": "DAILY",
                                     "beginDate": "2015-01-01", "endDate": "2026-11-10"})
            r.raise_for_status(); p.write_text(r.text); return
        except Exception as e:  # noqa: BLE001
            print(f"   retry {a + 1} {triplet}: {e}", flush=True); time.sleep(10 * (a + 1))


def soil(keys) -> pd.DataFrame:
    cache = DATA / "kssl_scan_conus_layers.csv"
    if cache.exists():
        lay = pd.read_csv(cache, dtype={"pedon_key": str})
    else:
        lay = m10.sda(f"""
        SELECT l.pedon_key, l.hzn_top, l.hzn_desgn, p.sand_total, p.clay_total, p.bulk_density_third_bar,
               p.water_retention_third_bar, c.organic_carbon_walkley_black, c.total_carbon_ncs,
               c.caco3_lt_2_mm, c.estimated_organic_carbon
        FROM lab_layer l
        LEFT JOIN lab_physical_properties p ON p.labsampnum = l.labsampnum
        LEFT JOIN lab_chemical_properties c ON c.labsampnum = l.labsampnum
        WHERE l.pedon_key IN ({",".join(keys)}) AND l.hzn_top < 10""")
        lay.to_csv(cache, index=False)
    num = lay.columns.drop(["pedon_key", "hzn_desgn"])
    lay[num] = lay[num].apply(pd.to_numeric, errors="coerce")
    lay = lay.sort_values(["pedon_key", "hzn_top"]).drop_duplicates("pedon_key")
    bd = lay["bulk_density_third_bar"]
    oc = lay["organic_carbon_walkley_black"].fillna(lay["estimated_organic_carbon"])
    oc = oc.fillna(lay["total_carbon_ncs"].where(lay["caco3_lt_2_mm"].fillna(0) < 1))
    return pd.DataFrame({"pedon": lay["pedon_key"].astype(str), "hzn": lay["hzn_desgn"], "sand": lay["sand_total"],
                         "clay": lay["clay_total"], "bd": bd, "oc": oc,
                         "air": 1 - bd / 2.65 - lay["water_retention_third_bar"] * bd / 100,
                         "ap": lay["hzn_desgn"].fillna("").str.match(r"^\d*Ap").astype(int)})


def climate(df: pd.DataFrame) -> pd.DataFrame:
    for v in ("ppt", "tmean", "vpdmax"):
        vals = []
        for y in range(2016, 2025):
            with rasterio.open(DATA / "prism" / f"prism_{v}_us_25m_{y}.tif") as src:
                a = np.array([x[0] for x in src.sample(zip(df["lon"], df["lat"]))], float)
                vals.append(np.where(a <= -9999, np.nan, a))
        df[v] = np.nanmean(vals, axis=0)
    return df


def partial(d, y, v, xs, nb=2000):
    d = d.dropna(subset=[y, v] + xs)
    r = d[[y, v] + xs].rank().reset_index(drop=True)
    X = np.column_stack([np.ones(len(r))] + [r[c].to_numpy() for c in xs])

    def f(rr, XX):
        e = [rr[c].to_numpy() - XX @ np.linalg.lstsq(XX, rr[c].to_numpy(), rcond=None)[0] for c in (y, v)]
        return np.corrcoef(*e)[0, 1]

    bs = [f(r.iloc[j].reset_index(drop=True), X[j]) for j in (rng.integers(0, len(r), len(r)) for _ in range(nb))]
    return f(r, X), *np.nanpercentile(bs, [2.5, 97.5]), len(d)


def slope(d, y, xs, nb=2000):
    d = d.dropna(subset=[y, "air"] + xs)
    X = np.column_stack([np.ones(len(d)), d["air"]] + [(d[c] - d[c].mean()) / d[c].std() for c in xs])
    yy = np.log(d[y].to_numpy())
    b = np.linalg.lstsq(X, yy, rcond=None)[0][1]
    bs = np.array([np.linalg.lstsq(X[j], yy[j], rcond=None)[0][1] for j in (rng.integers(0, len(d), len(d)) for _ in range(nb))])
    return b, *np.percentile(bs, [2.5, 97.5]), len(d)


def main() -> None:
    st = stations()
    print(f"CONUS SCAN stations with a numeric pedon code: {len(st)}", flush=True)
    for t in st["id"]:
        download(t)
    recs = []
    for r in st.itertuples():
        try:
            s = m06.scan_series(r.id)
        except Exception:  # noqa: BLE001
            continue
        s = s[s.index >= "2015-03-31"]
        if len(s) < 200:
            continue
        try:
            recs.append({"id": r.id, **m10.station_k(s)})
        except ValueError:
            continue
    k = pd.DataFrame(recs)
    eco = gpd.read_file(HERE.parent / "data" / "raw" / "ecoregions" / "us_eco_l3.shp")
    gp = eco[eco["NA_L1NAME"].str.upper() == "GREAT PLAINS"].to_crs(4326).union_all()
    d = st[["id", "name", "stateCode", "lat", "lon", "pedon"]].astype({"pedon": str})
    d["great_plains"] = gpd.GeoSeries(gpd.points_from_xy(d.lon, d.lat), crs=4326).within(gp).to_numpy()
    d = climate(d.merge(k, on="id").merge(soil(st["pedon"].astype(str).tolist()), on="pedon", how="left"))
    d.to_csv(PROC / "scan_national_stations.csv", index=False, float_format="%.5f")
    print(f"stations with k_wet: {d.k_wet_all.notna().sum()}; with measured air-filled porosity too: "
          f"{(d.k_wet_all.notna() & d.air.notna()).sum()} (Great Plains {(d.k_wet_all.notna() & d.air.notna() & d.great_plains).sum()})")
    clim = ["ppt", "vpdmax", "tmean"]
    out = []
    for region, sub in (("CONUS", d), ("Great Plains", d[d.great_plains]), ("outside Great Plains", d[~d.great_plains])):
        for o in ("k_wet_all", "k_dry_all"):
            for v in ("air", "ap", "sand", "oc"):
                for ctrl, xs in (("none", []), ("ppt+vpdmax+tmean", clim)):
                    if xs:
                        rho, lo, hi, n = partial(sub, o, v, xs)
                    else:
                        x = sub.dropna(subset=[o, v]); rho = x[o].corr(x[v], method="spearman"); n = len(x)
                        bs = [x.iloc[j][[o, v]].corr(method="spearman").iloc[0, 1]
                              for j in (rng.integers(0, n, n) for _ in range(1000))]
                        lo, hi = np.nanpercentile(bs, [2.5, 97.5])
                    out.append({"region": region, "outcome": o, "soil": v, "climate_control": ctrl,
                                "stat": "partial Spearman" if xs else "Spearman", "value": rho, "lo": lo, "hi": hi, "n": n})
            for lab, xs in (("ppt+vpdmax+tmean", clim), ("ppt+vpdmax+tmean+sand+clay", clim + ["sand", "clay"])):
                # with texture held fixed the slope is the structural effect, which is what the
                # texture-adjusted KSSL Ap - A change (14) needs
                b, lo, hi, n = slope(sub, o, xs)
                out.append({"region": region, "outcome": o, "soil": "air", "climate_control": lab,
                            "stat": "slope ln k per unit air", "value": b, "lo": lo, "hi": hi, "n": n})
                out.append({"region": region, "outcome": o, "soil": "air", "climate_control": lab,
                            "stat": "expected crop/grass ratio (air -0.046)", "value": np.exp(b * D_AIR),
                            "lo": np.exp(hi * D_AIR), "hi": np.exp(lo * D_AIR), "n": n})
    res = pd.DataFrame(out)
    res.to_csv(PROC / "scan_national_anchor.csv", index=False, float_format="%.4f")
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
