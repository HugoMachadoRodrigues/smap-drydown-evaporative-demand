"""Station anchor: KSSL lab properties of the SCAN pedons and the wet/dry loss rates at each station.

Soil: the SCAN pedon codes are KSSL pedon keys. Lab data come from the NCSS Lab Data Mart tables in
    Soil Data Access (lab_layer, lab_physical_properties, lab_chemical_properties,
    lab_calculations_including_estimates_and_default_values). The surface layer is the shallowest
    layer starting above 10 cm (it holds the 5 cm sensor). Variables: sand, clay, bulk density at
    1/3 bar, water retained at 1/3 and 15 bar (weight %), organic carbon (Walkley-Black or total C
    when no carbonates), aggregate stability, and air-filled pores at 1/3 bar (macroporosity proxy).
Land use: CDL 2015-2021 cropland share within 100 m and 1 km of each station (stable crop years).
Loss function: the station series of 06, drydowns with the same rules as SMAP (05), and the same
    k_wet / k_dry / boost of 09, here with each station's own theta_w and 95th percentile.

Outputs: data/processed/station_pedons.csv, station_loss_function.csv
Run:     python analysis/10_station_pedons.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).parent


def load(name: str, fname: str):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


m06 = load("m06", "06_station_drydowns.py")
m09 = load("m09", "09_loss_function.py")
PROC, DATA = m06.PROC, m06.DATA
SDA = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"


def sda(query: str) -> pd.DataFrame:
    r = requests.post(SDA, data={"query": query, "format": "JSON+COLUMNNAME"}, timeout=180)
    r.raise_for_status()
    js = json.loads(r.text) if r.text.lstrip().startswith("{") else {}
    if "Table" not in js:
        raise RuntimeError(f"SDA returned no table: {r.text[:300]}")
    t = js["Table"]
    return pd.DataFrame(t[1:], columns=t[0])


def pedons(keys: list[str]) -> pd.DataFrame:
    cache = DATA / "kssl_scan_layers.csv"
    if cache.exists():
        lay = pd.read_csv(cache, dtype={"pedon_key": str})
    else:
        ks = ",".join(k for k in keys if k.isdigit())  # numeric keys only ('2018MO' is not a KSSL key)
        lay = sda(f"""
        SELECT l.pedon_key, l.labsampnum, l.hzn_top, l.hzn_bot, l.hzn_desgn,
               p.sand_total, p.clay_total, p.bulk_density_third_bar, p.water_retention_third_bar,
               p.water_retention_15_bar, p.aggregate_stability_05_2_mm,
               c.organic_carbon_walkley_black, c.total_carbon_ncs, c.caco3_lt_2_mm, c.estimated_organic_carbon,
               k.pores_drained_third_bar_ws, k.bulk_density_3rd_bar_for_calc
        FROM lab_layer l
        LEFT JOIN lab_physical_properties p ON p.labsampnum = l.labsampnum
        LEFT JOIN lab_chemical_properties c ON c.labsampnum = l.labsampnum
        LEFT JOIN lab_calculations_including_estimates_and_default_values k ON k.labsampnum = l.labsampnum
        WHERE l.pedon_key IN ({ks})""")
        lay.to_csv(cache, index=False)
    num = lay.columns.drop(["pedon_key", "labsampnum", "hzn_desgn"])
    lay[num] = lay[num].apply(pd.to_numeric, errors="coerce")
    lay = lay[lay["hzn_top"] < 10].sort_values(["pedon_key", "hzn_top"]).drop_duplicates("pedon_key")
    oc = lay["organic_carbon_walkley_black"].fillna(lay["estimated_organic_carbon"])
    oc = oc.fillna(lay["total_carbon_ncs"].where(lay["caco3_lt_2_mm"].fillna(0) < 1))
    bd = lay["bulk_density_third_bar"].fillna(lay["bulk_density_3rd_bar_for_calc"])
    return pd.DataFrame({"pedon": lay["pedon_key"], "hzn": lay["hzn_desgn"], "top_cm": lay["hzn_top"],
                         "bot_cm": lay["hzn_bot"], "sand": lay["sand_total"], "clay": lay["clay_total"],
                         "bd": bd, "w33": lay["water_retention_third_bar"] * bd / 100,
                         "w1500": lay["water_retention_15_bar"] * bd / 100, "oc": oc,
                         "agg_stab": lay["aggregate_stability_05_2_mm"],
                         "air_pores_33": lay["pores_drained_third_bar_ws"] / 100}).reset_index(drop=True)


def cdl_share(st: pd.DataFrame) -> pd.DataFrame:
    """Cropland share (CDL classes 1-61, 66-77, 204-254) within 100 m and 1 km, mean of 2015-2021."""
    import planetary_computer as pc
    import pystac_client
    import rasterio
    from pyproj import Transformer
    cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
    crop = np.zeros(256, bool); crop[1:62] = True; crop[66:78] = True; crop[204:255] = True
    out = []
    for r in st.itertuples():
        vals = {100: [], 1000: []}
        items = cat.search(collections=["usda-cdl"], intersects={"type": "Point", "coordinates": [r.lon, r.lat]},
                           datetime="2015/2021", query={"usda_cdl:type": {"eq": "cropland"}}).items()
        for it in items:
            with rasterio.open(it.assets["cropland"].href) as src:
                x, y = Transformer.from_crs(4326, src.crs, always_xy=True).transform(r.lon, r.lat)
                row, col = src.index(x, y)
                win = rasterio.windows.Window(col - 34, row - 34, 69, 69)  # ~1 km at 30 m
                a = src.read(1, window=win, boundless=True, fill_value=0)
            yy, xx = np.mgrid[-34:35, -34:35] * 30.0
            dist = np.hypot(yy, xx)
            for rad in vals:
                m = (dist <= rad) & (a > 0)
                if m.any():
                    vals[rad].append(crop[a[m]].mean())
        out.append({"network": r.network, "id": r.id, "crop_100m": np.mean(vals[100]) if vals[100] else np.nan,
                    "crop_1km": np.mean(vals[1000]) if vals[1000] else np.nan, "cdl_years": len(vals[100])})
        print(f"   {r.network} {r.name}: crop 100 m {out[-1]['crop_100m']:.2f}, 1 km {out[-1]['crop_1km']:.2f}",
              flush=True)
    return pd.DataFrame(out)


def station_k(s: pd.Series) -> dict:
    t = ((s.index - s.index[0]).days).to_numpy()
    th = s.to_numpy(dtype=float)
    th_w, p95 = float(np.percentile(th, 1)) - 0.005, float(np.percentile(th, 95))
    rows = []
    for e in m06.dd.events_for(t, th, th, th):
        dt = np.diff(t[e]).astype(float)
        mid = (th[e][1:] + th[e][:-1]) / 2
        rows.append(np.column_stack([np.full(len(dt), s.index[e[0]].month), mid, -np.diff(th[e]) / dt]))
    pr = pd.DataFrame(np.vstack(rows), columns=["month", "theta_mid", "loss_rate"])
    pr = pr[pr["loss_rate"] > 0]
    rel = (pr["theta_mid"] - th_w) / (p95 - th_w)
    k = pr["loss_rate"] / (pr["theta_mid"] - th_w).clip(lower=0.005)
    season = pr["month"].astype(int).map(m09.SEASON)
    rec = {"theta_w": th_w, "theta_p95": p95}
    for sname, msk in [("all", season != "DJF"), ("MAM", season == "MAM"), ("JJA", season == "JJA"),
                       ("SON", season == "SON")]:
        wet, dry = k[msk & (rel > 0.7)], k[msk & (rel >= 0.2) & (rel < 0.5)]
        rec[f"k_wet_{sname}"] = wet.median() if len(wet) >= 15 else np.nan
        rec[f"k_dry_{sname}"] = dry.median() if len(dry) >= 15 else np.nan
        rec[f"boost_{sname}"] = rec[f"k_wet_{sname}"] / rec[f"k_dry_{sname}"]
    return rec


def main() -> None:
    st = pd.read_csv(PROC / "stations.csv", dtype={"id": str, "pedon": str})
    ped = pedons(st["pedon"].dropna().unique().tolist())
    st2 = st.merge(ped, on="pedon", how="left")
    lu_cache = DATA / "station_cdl.csv"
    lu = pd.read_csv(lu_cache, dtype={"id": str}) if lu_cache.exists() else cdl_share(st)
    lu.to_csv(lu_cache, index=False)
    st2 = st2.merge(lu, on=["network", "id"], how="left")
    st2.to_csv(PROC / "station_pedons.csv", index=False, float_format="%.4f")
    print(f"pedons with surface-layer lab data: {st2['sand'].notna().sum()} of {st['pedon'].notna().sum()}")
    print(st2.loc[st2["sand"].notna(), ["name", "hzn", "top_cm", "sand", "clay", "bd", "oc", "air_pores_33",
                                        "agg_stab", "crop_100m", "crop_1km"]].round(2).to_string(index=False))

    recs = []
    for r in st.itertuples():
        try:
            s = m06.uscrn_series(r.name) if r.network == "USCRN" else m06.scan_series(r.id)
        except Exception:  # noqa: BLE001
            continue
        s = s[s.index >= "2015-03-31"]
        if len(s) < 200:
            continue
        recs.append({"network": r.network, "id": r.id, **station_k(s)})
    lf = st2.merge(pd.DataFrame(recs), on=["network", "id"], how="inner")
    lf.to_csv(PROC / "station_loss_function.csv", index=False, float_format="%.5f")
    cols = ["k_wet_all", "k_dry_all", "boost_all", "k_wet_JJA"]
    print(lf[cols].describe().round(3).to_string())
    soil = ["sand", "clay", "bd", "oc", "air_pores_33", "agg_stab", "crop_100m", "crop_1km"]
    sub = lf.dropna(subset=["sand"])
    print(f"\nSpearman correlations, {len(sub)} SCAN stations with pedon data")
    print(sub[soil + cols].corr(method="spearman").loc[soil, cols].round(2).to_string())


if __name__ == "__main__":
    main()
