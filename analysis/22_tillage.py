"""Does residue-retaining tillage weaken the faster 9 km wet-stage loss over cropland?

If the crop excess is stage-1 evaporation from exposed soil (19-21), it should be smaller where
cropland is under no-till (residue mulch) and larger where tillage is intensive. Tile drainage is
tested directly too.

County data: USDA NASS 2022 Census of Agriculture, Volume 1 Chapter 2 (county level), table
"Land Use Practices: 2022 and 2017", text files per state. Per county, averaged over 2017 and 2022:
    notill    no-till acres / (no-till + reduced + intensive tillage acres)
    intensive intensive or conventional tillage acres / same total
    cover     cover-crop acres / same total
    tile      tile-drained acres / same total
(D) (withheld) entries are treated as missing. Each 9 km cell takes the county of its centre
(TIGER/Line 2022 cartographic boundaries, 1:500k).

Model: the local FE design of 18 with interactions (f_crop - f_grass) x z(practice); the county
practice share itself is absorbed only partly by the 1 degree block FE, so it also enters as a
main effect.

Outputs: data/processed/county_tillage.csv, tillage_interaction.csv
Run:     python analysis/22_tillage.py
"""

from __future__ import annotations

import os
import re
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap")) / "census"
BASE = ("https://www.nass.usda.gov/sites/default/files/publications/agcensus/2022/Full_Report/"
        "Volume_1,_Chapter_2_County_Level/{name}/{ab}v1.txt")
COUNTIES = "https://www2.census.gov/geo/tiger/GENZ2022/shp/cb_2022_us_county_500k.zip"
STATES = {"AL": "Alabama", "AZ": "Arizona", "AR": "Arkansas", "CA": "California", "CO": "Colorado",
          "CT": "Connecticut", "DE": "Delaware", "FL": "Florida", "GA": "Georgia", "ID": "Idaho",
          "IL": "Illinois", "IN": "Indiana", "IA": "Iowa", "KS": "Kansas", "KY": "Kentucky",
          "LA": "Louisiana", "ME": "Maine", "MD": "Maryland", "MA": "Massachusetts", "MI": "Michigan",
          "MN": "Minnesota", "MS": "Mississippi", "MO": "Missouri", "MT": "Montana", "NE": "Nebraska",
          "NV": "Nevada", "NH": "New Hampshire", "NJ": "New Jersey", "NM": "New Mexico", "NY": "New York",
          "NC": "North Carolina", "ND": "North Dakota", "OH": "Ohio", "OK": "Oklahoma", "OR": "Oregon",
          "PA": "Pennsylvania", "RI": "Rhode Island", "SC": "South Carolina", "SD": "South Dakota",
          "TN": "Tennessee", "TX": "Texas", "UT": "Utah", "VT": "Vermont", "VA": "Virginia",
          "WA": "Washington", "WV": "West Virginia", "WI": "Wisconsin", "WY": "Wyoming"}
ITEMS = {"Land drained by tile": "tile", "Cropland on which no-till practices": "notill",
         "Cropland on which conservation or reduced tillage": "reduced",
         "Cropland on which intensive or conventional tillage": "intensive",
         "Cropland planted to a cover crop": "cover"}
COV = ["sand", "clay", "ppt", "tmean", "vpdmax"]
rng = np.random.default_rng(20261115)


def num(s: str) -> float:
    s = s.strip().replace(",", "")
    return 0.0 if s == "-" else (float(s) if re.fullmatch(r"\d+(\.\d+)?", s) else np.nan)


def parse_state(ab: str, name: str) -> pd.DataFrame:
    f = DATA / f"{ab.lower()}v1.txt"
    if not f.exists():
        r = requests.get(BASE.format(name=name.replace(" ", "_"), ab=ab.lower()), timeout=300)
        r.raise_for_status()
        f.write_bytes(r.content)
    lines = f.read_bytes().decode("latin-1").splitlines()
    recs, cols, item, inside = [], None, None, False
    for ln in lines:
        if re.match(r"Table \d+\.\s+Land Use Practices:", ln):
            inside, cols = True, None
            continue
        if inside and re.match(r"Table \d+\.", ln):
            inside = False
        if not inside:
            continue
        if ln.strip().startswith("Item") and ":" in ln:
            cols = [c.strip() for c in ln.split(":")[1:]]
            continue
        if cols is None:
            continue
        lab = ln.split(":")[0]
        for k, v in ITEMS.items():
            if lab.strip().startswith(k):
                item = v
        if item and ("acres, 2022" in lab or (lab.strip() == "2017" and recs and recs[-1][3] == "a22")):
            yr = "2022" if "acres, 2022" in lab else "2017"
            vals = ln.split(":", 1)[1].split()
            for c, v in zip(cols, vals):
                recs.append((ab, c, item, "a22" if yr == "2022" else "a17", num(v)))
            if yr == "2017":
                item = None
    d = pd.DataFrame(recs, columns=["st", "county", "item", "yr", "acres"])
    return d


def county_table() -> pd.DataFrame:
    DATA.mkdir(parents=True, exist_ok=True)
    d = pd.concat([parse_state(a, n) for a, n in STATES.items()])
    d = d[d.county != d.st.map(STATES)]  # drop the state column
    w = d.pivot_table(index=["st", "county"], columns=["item", "yr"], values="acres", aggfunc="first")
    out = pd.DataFrame(index=w.index)
    for yr in ("a22", "a17"):
        tot = w[("notill", yr)] + w[("reduced", yr)] + w[("intensive", yr)]
        for k in ("notill", "intensive", "cover", "tile"):
            out[f"{k}_{yr}"] = w[(k, yr)] / tot
    for k in ("notill", "intensive", "cover", "tile"):
        out[k] = out[[f"{k}_a22", f"{k}_a17"]].mean(axis=1)
    return out[["notill", "intensive", "cover", "tile"]].reset_index()


def norm(s: pd.Series) -> pd.Series:
    return (s.str.lower().str.replace(r"[^a-z]", "", regex=True)
            .str.replace(r"(county|parish|city)$", "", regex=True).str.replace("saint", "st"))


def cells_to_counties(d: pd.DataFrame, ct: pd.DataFrame) -> pd.DataFrame:
    z = DATA / "cb_2022_us_county_500k.zip"
    if not z.exists():
        z.write_bytes(requests.get(COUNTIES, timeout=300).content)
    g = gpd.read_file(f"zip://{z}")[["STUSPS", "NAME", "geometry"]]
    pts = gpd.GeoDataFrame(d[[]], geometry=gpd.points_from_xy(d.lon, d.lat), crs=4326).to_crs(g.crs)
    j = gpd.sjoin(pts, g, how="left", predicate="within")
    j = j[~j.index.duplicated()]
    j["key"] = j.STUSPS + "|" + norm(j.NAME)
    ct = ct.assign(key=ct.st + "|" + norm(ct.county)).drop_duplicates("key").set_index("key")
    m = ct.reindex(j.key)[["notill", "intensive", "cover", "tile"]]
    m.index = j.index
    print(f"   cells matched to a county with tillage data: {m.notill.notna().mean():.1%}", flush=True)
    return m


def within(X, y, fe):
    Xd = pd.DataFrame(X).groupby(fe).transform(lambda s: s - s.mean()).to_numpy()
    yd = y - pd.Series(y).groupby(fe).transform("mean").to_numpy()
    return np.linalg.lstsq(Xd, yd, rcond=None)[0][:2]


def fe(d, o, mod, nb=300):
    e = d[(d[o] > 0)].dropna(subset=[o, mod] + COV)
    fe_ = (np.floor(e.lat) * 1000 + np.floor(e.lon)).to_numpy()
    Z = (e[COV + [mod]] - e[COV + [mod]].mean()) / e[COV + [mod]].std()
    x = (e.f_stable_crop - e.f_stable_grass).to_numpy()
    X = np.column_stack([x, x * Z[mod], Z[mod]] + [Z[c] for c in COV] + [Z[c] ** 2 for c in COV])
    y = np.log(e[o].to_numpy())
    b = within(X, y, fe_)
    blk = (np.floor(e.lat / 2) * 1000 + np.floor(e.lon / 2)).to_numpy()
    ub = np.unique(blk); idx = {k: np.flatnonzero(blk == k) for k in ub}
    bs = np.array([within(X[ii], y[ii], fe_[ii]) for ii in
                   (np.concatenate([idx[k] for k in rng.choice(ub, ub.size)]) for _ in range(nb))])
    lo, hi = np.percentile(bs[:, 1], [2.5, 97.5])
    return {"outcome": o, "moderator": mod, "cells": len(e), "sd_moderator": e[mod].std(),
            "ratio_at_mean": np.exp(2 * b[0]), "x_per_sd": np.exp(2 * b[1]),
            "ci_lo": np.exp(2 * lo), "ci_hi": np.exp(2 * hi)}


def main() -> None:
    ct = county_table()
    ct.to_csv(PROC / "county_tillage.csv", index=False, float_format="%.4f")
    print(f"{len(ct):,} counties; median no-till share {ct.notill.median():.2f}", flush=True)
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    d = d.join(pd.read_csv(PROC / "cell_stage_k_conus.csv").set_index("cell"))
    d = d.join(cells_to_counties(d, ct))
    recs = []
    for o in ("k_wet_all", "k_wet_early", "k_wet_MAM", "k_wet_SON", "k_dry_all"):
        for mod in ("notill", "intensive", "cover", "tile"):
            recs.append(fe(d, o, mod)); print(recs[-1], flush=True)
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "tillage_interaction.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
