"""NEON crop vs grass pairs: eddy-covariance fluxes, near-surface soil moisture and precipitation, Apr-Oct.

Pairs (NEON terrestrial sites with towers):
    KONA  Konza Prairie Agroecosystem (cropland)   vs  KONZ  Konza Prairie Biological Station (tallgrass prairie), ~5 km
    STER  North Sterling (dryland cropland)         vs  CPER  Central Plains Experimental Range (shortgrass steppe)
Products (basic package):
    DP4.00200.001  bundled eddy covariance (HDF5): latent heat LE and sensible heat H, turbulent (turb) and
                   net surface-atmosphere exchange (nsae), 30 min, with the final quality flags (filtered later)
    DP1.00094.001  soil water content: top sensor of each soil plot (VER 501), 30 min, final QF
    DP1.00044.001  precipitation, weighing gauge, daily (KONZ, CPER); DP1.00046.001 throughfall, 30 min -> daily
                   (STER, KONA). DP1.00006.001 returned no files for these sites.
An optional (free) NEON API token raises the rate limit; it is read from $NEON_API_TOKEN or the file ~/.neon_token
and is never printed or written anywhere. Without it the public API is used at the anonymous rate limit.
Only the needed series are kept (parquet per site/product/month); the downloaded HDF5 files are deleted.

Outputs: $GEODERMA_DATA/neon/{site}/{product}_{YYYY-MM}.parquet
Run:     python analysis/32a_neon_download.py
"""

from __future__ import annotations

import io
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import requests

DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
OUT = DATA / "neon"
API = "https://data.neonscience.org/api/v0"
SITES = ["KONA", "KONZ", "STER", "CPER"]
MONTHS = [f"{y}-{m:02d}" for y in range(2017, 2025) for m in range(4, 11)]


def token() -> str:
    t = os.environ.get("NEON_API_TOKEN")
    if not t:
        f = Path.home() / ".neon_token"
        t = f.read_text().strip() if f.exists() else ""
    if not t:
        print("No NEON token found: using the anonymous rate limit (see https://data.neonscience.org/data-api)")
    return t


S = requests.Session()
if token():
    S.headers["X-API-Token"] = token()


def files(dp: str, site: str, month: str) -> list[dict]:
    r = S.get(f"{API}/data/{dp}/{site}/{month}", params={"package": "basic"}, timeout=120)
    if r.status_code == 404:
        return []
    r.raise_for_status()
    return (r.json().get("data") or {}).get("files", [])


def get(url: str) -> bytes:
    r = S.get(url, timeout=600)
    r.raise_for_status()
    return r.content


def flux(site: str, month: str) -> pd.DataFrame | None:
    fs = [f for f in files("DP4.00200.001", site, month) if f["name"].endswith((".h5", ".h5.gz")) and "nsae" in f["name"]]
    if not fs:
        return None
    raw = get(fs[0]["url"])
    if fs[0]["name"].endswith(".gz"):
        import gzip
        raw = gzip.decompress(raw)
    out = {}
    with h5py.File(io.BytesIO(raw), "r") as h:
        for var, name in (("fluxH2o", "LE"), ("fluxTemp", "H")):
            for kind in ("turb", "nsae"):  # turbulent flux at tower height; nsae adds the storage term
                d = h[f"{site}/dp04/data/{var}/{kind}"][:]
                q = h[f"{site}/dp04/qfqm/{var}/{kind}"][:]
                t = pd.to_datetime(pd.Series(d["timeBgn"]).str.decode("utf-8"), utc=True)
                out[f"{name}_{kind}"] = pd.Series(d["flux"].astype(float), index=t)
                out[f"qf_{name}_{kind}"] = pd.Series(q["qfFinl"].astype(float), index=t)
    return pd.DataFrame(out)


def soil_water(site: str, month: str) -> pd.DataFrame | None:
    fs = files("DP1.00094.001", site, month)
    sw = [f for f in fs if "SWS_30_minute" in f["name"] and ".501." in f["name"]]
    if not sw:
        return None
    parts = {}
    for f in sw:
        plot = f["name"].split(".")[6]  # HOR index (soil plot)
        d = pd.read_csv(io.BytesIO(get(f["url"])))
        t = pd.to_datetime(d.startDateTime, utc=True)
        parts[f"vswc_{plot}"] = pd.Series(d.VSWCMean.where(d.VSWCFinalQF == 0).to_numpy(), index=t)
    pos = [f for f in fs if "sensor_positions" in f["name"]]
    df = pd.DataFrame(parts)
    if pos:  # keep the installed depths of the top sensors (m, negative down)
        p = pd.read_csv(io.BytesIO(get(pos[0]["url"])))
        p = p[p.columns[p.columns.str.contains("VER|zOffset|HOR", case=False)]]
        df.attrs["positions"] = p.to_json()
    return df


def precip(site: str, month: str) -> pd.DataFrame | None:
    """Daily precipitation: weighing gauge (DP1.00044.001, WEIPRE_daily) where present, else throughfall
    (DP1.00046.001, 30 min, summed per UTC day; mean of the throughfall collectors)."""
    fs = [f for f in files("DP1.00044.001", site, month) if "WEIPRE_daily" in f["name"]]
    if fs:
        d = pd.read_csv(io.BytesIO(get(fs[0]["url"])))
        v = d.precipBulk.where(d.finalQF == 0)
        return pd.DataFrame({"P": v.to_numpy(), "gauge": "weighing"}, index=pd.to_datetime(d.date))
    fs = [f for f in files("DP1.00046.001", site, month) if "THRPRE_30min" in f["name"] and f["name"].endswith(".csv")]
    if not fs:
        return None
    parts = []
    for f in fs:
        d = pd.read_csv(io.BytesIO(get(f["url"])))
        col = [c for c in d.columns if c.lower().endswith("precipbulk")][0]
        qc = [c for c in d.columns if c.lower().endswith("finalqf")]
        v = d[col].where(d[qc[0]] == 0) if qc else d[col]
        t = pd.to_datetime(d.startDateTime, utc=True)
        parts.append(pd.Series(v.to_numpy(), index=t).resample("1D").sum(min_count=40))
    daily = pd.concat(parts, axis=1).mean(axis=1)
    daily.index = daily.index.tz_convert(None)
    return pd.DataFrame({"P": daily.to_numpy(), "gauge": "throughfall"}, index=daily.index)


def main() -> None:
    for site in SITES:
        (OUT / site).mkdir(parents=True, exist_ok=True)
        for month in MONTHS:
            for prod, fn in (("flux", flux), ("swc", soil_water), ("precip", precip)):
                f = OUT / site / f"{prod}_{month}.parquet"
                if f.exists():
                    continue
                try:
                    df = fn(site, month)
                except Exception as e:
                    print(f"   {site} {month} {prod}: {type(e).__name__} {str(e)[:120]}", flush=True)
                    continue
                if df is None or df.empty:
                    continue
                pos = df.attrs.pop("positions", None)
                df.to_parquet(f)
                if pos:
                    (OUT / site / f"swc_positions_{month}.json").write_text(pos)
            print(f"{site} {month} done", flush=True)


if __name__ == "__main__":
    main()
