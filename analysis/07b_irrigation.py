"""Irrigated fraction of every SMAP 9 km cell, from USGS MIrAD-US 2017 (250 m, 1 = irrigated).

Source: Shrestha et al. (2021), MIrAD-US version 4, ScienceBase 5db08e84e4b0b0c58b56e04f,
file mirad250m_17v4.zip, downloaded from ScienceBase and unzipped to $GEODERMA_DATA/mirad/ by fetch() below
(https://www.sciencebase.gov/catalog/item/5db08e84e4b0b0c58b56e04f). Warped to the same 0.02 deg grid as 07
(average of 0/1 = irrigated share) and averaged into the EASE-Grid 2.0 9 km cells.

Output: data/processed/cell_irrigation.csv
Run:    python analysis/07b_irrigation.py
"""

from __future__ import annotations

import importlib.util
import zipfile
from pathlib import Path

import requests

import pandas as pd

import sys as _sys
_sys.path.insert(0, str(Path(__file__).parent))
import region  # noqa: E402
RS = region.SFX

spec = importlib.util.spec_from_file_location("cov", Path(__file__).with_name("07_cell_covariates.py"))
cov = importlib.util.module_from_spec(spec); spec.loader.exec_module(cov)


SB_ITEM = "https://www.sciencebase.gov/catalog/item/5db08e84e4b0b0c58b56e04f"
ZIP_NAME = "mirad250m_17v4.zip"


def fetch() -> Path:
    """Download and unzip MIrAD-US 2017 (250 m) from ScienceBase unless it is already there."""
    out = cov.DATA / "mirad"
    tif = out / "mirad250m_17v4" / "mirad250_17v4.tif"
    if tif.exists():
        return tif
    out.mkdir(parents=True, exist_ok=True)
    files = requests.get(SB_ITEM, params={"format": "json", "fields": "files"}, timeout=60).json()["files"]
    url = next(f["url"] for f in files if f["name"] == ZIP_NAME)
    z = out / ZIP_NAME
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(z, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    zipfile.ZipFile(z).extractall(out)
    return tif


def main() -> None:
    cells = pd.read_csv(cov.PROC / f"drydown_cells{cov.RS}.csv")[["cell"]].set_index("cell")
    a = cov.warp(str(fetch()), nodata=255)
    s = cov.to_cells(a, cov.pixel_cells(), cells.index).rename("irr_frac").fillna(0.0)
    s.to_frame().to_csv(cov.PROC / f"cell_irrigation{cov.RS}.csv", float_format="%.4f")
    print(s.describe().round(3).to_string())
    print(f"cells with > 5% irrigated: {(s > 0.05).sum():,}")


if __name__ == "__main__":
    main()
