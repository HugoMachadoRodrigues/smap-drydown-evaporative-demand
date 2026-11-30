"""Download SMAP L3 enhanced 9 km (SPL3SMP_E v006) over the Great Plains through OPeNDAP.

Faster alternative to 02_smap_download.py (Harmony jobs were throttled to ~9%/h when run per
year in parallel). Each daily granule is read through the Earthdata Cloud OPeNDAP (Hyrax) server
with a DAP4 constraint that keeps only the Great Plains rows and columns of the global
EASE-Grid 2.0 9 km grid and the variables below, so each day is a few hundred kB. Requests run
in parallel; files already present are skipped, so the script can be rerun to resume.

With SMAP_EXTRA=1 the AM brightness temperatures (tb_v/h_corrected) and the SCA-H and SCA-V soil
moisture go to <dir>_extra (used by 25). With REGION=conus (region.py) the window is the conterminous US; the AM pass goes to smap_dap_conus
and, with SMAP_PASS=PM, the PM pass to smap_dap_conus_pm.

Outputs: $GEODERMA_DATA/smap_dap[_conus]/<year>/<granule>.nc4  (+ grid_index.json with the row/col window)
Run:     python analysis/02b_smap_opendap.py   (REGION=conus for CONUS)
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import earthaccess
import numpy as np
from pyproj import Transformer

import sys
sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402

DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
PM_ONLY = region.CONUS and os.environ.get("SMAP_PASS", "").upper() == "PM"
EXTRA = os.environ.get("SMAP_EXTRA") == "1"  # AM brightness temperatures and alternative retrievals (25)
OUT = DATA / (region.SMAP_DIR + ("_pm" if PM_ONLY else "") + ("_extra" if EXTRA else ""))
COLLECTION = "C2938664763-NSIDC_CPRD"
DAP = f"https://opendap.earthdata.nasa.gov/collections/{COLLECTION}/granules"
START, END = "2015-03-31", "2026-11-10"
BBOX = region.BOX
EASE_RES = 9008.055210146
EASE_X0, EASE_Y0 = -17367530.44516138, 7314540.830638505
VARS = ("soil_moisture", "retrieval_qual_flag", "vegetation_opacity", "vegetation_water_content",
        "surface_temperature", "surface_flag", "freeze_thaw_fraction")
if EXTRA:
    VARS = ("tb_v_corrected", "tb_h_corrected", "soil_moisture_scah", "soil_moisture_scav",
            "retrieval_qual_flag_scah", "retrieval_qual_flag_scav")
THREADS = 16


def window() -> tuple[int, int, int, int]:
    lon = np.linspace(BBOX[0], BBOX[2], 200); lat = np.linspace(BBOX[1], BBOX[3], 200)
    LON, LAT = np.meshgrid(lon, lat)
    x, y = Transformer.from_crs(4326, 6933, always_xy=True).transform(LON.ravel(), LAT.ravel())
    cols = np.floor((np.asarray(x) - EASE_X0) / EASE_RES).astype(int)
    rows = np.floor((EASE_Y0 - np.asarray(y)) / EASE_RES).astype(int)
    return rows.min(), rows.max(), cols.min(), cols.max()


def constraint(r0, r1, c0, c1) -> str:
    sl = f"[{r0}:1:{r1}][{c0}:1:{c1}]"
    am = [f"/Soil_Moisture_Retrieval_Data_AM/{v}{sl}" for v in VARS]
    pm = [f"/Soil_Moisture_Retrieval_Data_PM/{v}_pm{sl}" for v in VARS]
    if not region.CONUS:
        return ";".join(am + pm)
    return ";".join(pm if PM_ONLY else am)  # CONUS: AM and PM in separate folders


def fetch(s, name: str, ce: str) -> str:
    y = name.split("_")[5][:4]
    # since 2026 some granule URs carry a suffix after ".h5" (e.g. ".h5_1MMe51bJ"): drop it in the file name
    fn = OUT / y / (name.split(".h5")[0] + ".nc4")
    if fn.exists() and fn.stat().st_size > 1000:
        return "skip"
    fn.parent.mkdir(parents=True, exist_ok=True)
    for a in range(5):
        try:
            r = s.get(f"{DAP}/{name}.dap.nc4", params={"dap4.ce": ce}, timeout=300)
            r.raise_for_status()
            tmp = fn.with_suffix(".part")
            tmp.write_bytes(r.content)
            tmp.rename(fn)
            return "ok"
        except Exception as e:  # noqa: BLE001
            err = str(e)[:120]
            time.sleep(5 * (a + 1))
    return f"fail {err}"


def main() -> None:
    earthaccess.login(strategy="netrc")
    s = earthaccess.get_requests_https_session()
    r0, r1, c0, c1 = window()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "grid_index.json").write_text(json.dumps({"row0": int(r0), "row1": int(r1), "col0": int(c0), "col1": int(c1),
                                                      "ease_res_m": EASE_RES, "x0": EASE_X0, "y0": EASE_Y0}))
    print(f"EASE2 9 km window rows {r0}-{r1}, cols {c0}-{c1} ({r1 - r0 + 1} x {c1 - c0 + 1})", flush=True)
    gr = earthaccess.search_data(short_name="SPL3SMP_E", version="006", temporal=(START, END))
    names = sorted({g["umm"]["GranuleUR"] for g in gr})
    print(f"{len(names)} granules", flush=True)
    ce = constraint(r0, r1, c0, c1)
    done = {"ok": 0, "skip": 0, "fail": 0}
    with ThreadPoolExecutor(THREADS) as ex:
        futs = {ex.submit(fetch, s, n, ce): n for n in names}
        for i, f in enumerate(as_completed(futs), 1):
            res = f.result()
            done[res.split()[0]] += 1
            if res.startswith("fail"):
                print(f"   {futs[f]}: {res}", flush=True)
            if i % 200 == 0:
                print(f"   {i}/{len(names)} {done}", flush=True)
    print(f"finished {done}", flush=True)


if __name__ == "__main__":
    main()
