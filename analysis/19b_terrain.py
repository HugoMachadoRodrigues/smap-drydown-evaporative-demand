"""Terrain of the 9 km cells in the local FE sample (19): mean slope and relief from Copernicus DEM 90 m.

For each 1 x 1 degree block, the DEM tiles (Planetary Computer cop-dem-glo-90) covering the block
plus a 0.1 degree margin are mosaicked; each cell takes the window of +/- 4.5 km around its centre:
    slope_mean  mean slope (degrees)
    relief      95th minus 5th percentile of elevation (m)
    elev        median elevation (m)

Output: data/processed/cell_terrain_conus.csv (read by 19 when present)
Run:    python analysis/19b_terrain.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import planetary_computer as pc
import pystac_client
import rasterio
from rasterio.merge import merge

PROC = Path(__file__).resolve().parents[1] / "data" / "processed"
cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1")


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv", usecols=["cell", "lon", "lat"])
    d["blk"] = list(zip(np.floor(d.lat).astype(int), np.floor(d.lon).astype(int)))
    out = []
    for k, (blk, g) in enumerate(d.groupby("blk")):
        la, lo = blk
        bb = (lo - 0.1, la - 0.1, lo + 1.1, la + 1.1)
        items = list(cat.search(collections=["cop-dem-glo-90"], bbox=bb).items())
        for attempt in range(4):
            try:
                srcs = [rasterio.open(pc.sign(it.assets["data"].href)) for it in items]
                z, tr = merge(srcs, bounds=bb)
                break
            except Exception as e:  # noqa: BLE001
                print("retry", blk, e, flush=True)
        z = z[0].astype(np.float32)
        dy = abs(tr.e) * 111320.0
        for cell, x, y in g[["cell", "lon", "lat"]].itertuples(index=False):
            dx = tr.a * 111320.0 * np.cos(np.radians(y))
            r0, c0 = int((tr.f - y) / abs(tr.e)), int((x - tr.c) / tr.a)
            hr, hc = int(4500 / dy), int(4500 / dx)
            w = z[max(r0 - hr, 0): r0 + hr + 1, max(c0 - hc, 0): c0 + hc + 1]
            gy, gx = np.gradient(w, dy, dx)
            s = np.degrees(np.arctan(np.hypot(gx, gy)))
            out.append((cell, float(np.nanmean(s)), float(np.nanpercentile(w, 95) - np.nanpercentile(w, 5)),
                        float(np.nanmedian(w))))
        if k % 20 == 0:
            print(f"   block {k}, {len(out):,} cells", flush=True)
    pd.DataFrame(out, columns=["cell", "slope_mean", "relief", "elev"]).to_csv(
        PROC / "cell_terrain_conus.csv", index=False, float_format="%.3f")
    print("done", len(out), flush=True)


if __name__ == "__main__":
    main()
