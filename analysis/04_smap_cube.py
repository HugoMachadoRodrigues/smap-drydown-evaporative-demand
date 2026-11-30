"""Stack the daily SMAP L3 enhanced files (02b) into one quality-filtered cube.

Kept: AM (06:00 descending) soil moisture, the baseline retrieval, with
    retrieval_qual_flag bit 0 = 0 (recommended quality),
    freeze_thaw_fraction <= 0.05 and surface_temperature >= 275.15 K (no frozen soil),
    0.02 <= soil moisture <= 0.60 m3/m3;
and the AM vegetation opacity (tau) and vegetation water content of the same retrievals, used
later as vegetation controls. The PM pass is stacked the same way for checks.

Outputs: $GEODERMA_DATA/smap_cube.npz  (dates; sm_am, sm_pm, vod_am, vwc_am as float16, NaN where
         rejected; row/col offsets of the EASE-Grid 2.0 9 km window)
Run:     python analysis/04_smap_cube.py
"""

from __future__ import annotations

import json
import os
from datetime import date
from pathlib import Path

import h5py
import numpy as np

import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402
RS = region.SFX

DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
SRC = DATA / region.SMAP_DIR


def read(path: Path, sfx: str, grp: str):
    with h5py.File(path) as h:
        g = h[grp]
        sm = g[f"soil_moisture{sfx}"][:].astype(np.float32)
        q = g[f"retrieval_qual_flag{sfx}"][:]
        ft = g[f"freeze_thaw_fraction{sfx}"][:].astype(np.float32)
        ts = g[f"surface_temperature{sfx}"][:].astype(np.float32)
        vod = g[f"vegetation_opacity{sfx}"][:].astype(np.float32)
        vwc = g[f"vegetation_water_content{sfx}"][:].astype(np.float32)
    ok = ((q & 1) == 0) & (sm >= 0.02) & (sm <= 0.60) & (ts >= 275.15) & ((ft <= 0.05) | (ft < 0))
    nan = np.float32(np.nan)
    return (np.where(ok, sm, nan), np.where(ok & (vod >= 0), vod, nan), np.where(ok & (vwc >= 0), vwc, nan))


def main() -> None:
    files = sorted(SRC.rglob("*.nc4"))
    # one file per day: when a day has several processing versions (_001, _002, ...), keep the last
    files = list({f.name.split("_")[5]: f for f in files}.values())
    idx = json.loads((SRC / "grid_index.json").read_text())
    dates = np.array([date(int(f.name.split("_")[5][:4]), int(f.name.split("_")[5][4:6]),
                           int(f.name.split("_")[5][6:8])) for f in files], dtype="datetime64[D]")
    with h5py.File(files[0]) as h:
        shape = h["Soil_Moisture_Retrieval_Data_AM/soil_moisture"].shape
    T = len(files)
    keys = ("sm_am", "vod_am", "vwc_am", "sm_pm")
    out = {k: np.full((T,) + shape, np.nan, np.float16) for k in keys}
    for i, f in enumerate(files):
        out["sm_am"][i], out["vod_am"][i], out["vwc_am"][i] = read(f, "", "Soil_Moisture_Retrieval_Data_AM")
        fpm = f if not region.CONUS else SRC.with_name(SRC.name + "_pm") / f.parent.name / f.name
        if fpm.exists():  # CONUS: the PM pass sits in its own folder
            out["sm_pm"][i] = read(fpm, "_pm", "Soil_Moisture_Retrieval_Data_PM")[0]
        if i % 500 == 0:
            print(f"   {i}/{T}", flush=True)
    for k, v in out.items():
        print(f"   {k}: {np.isfinite(v).mean() * 100:.1f}% of cell-days valid", flush=True)
    np.savez_compressed(DATA / region.CUBE, dates=dates, row0=idx["row0"], col0=idx["col0"], **out)
    print(f"saved {DATA / region.CUBE} ({(DATA / region.CUBE).stat().st_size / 1e6:.0f} MB)", flush=True)


if __name__ == "__main__":
    main()
