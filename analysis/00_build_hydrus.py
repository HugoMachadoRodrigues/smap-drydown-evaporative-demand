"""Download and compile the HYDRUS-1D 4.08 Fortran source used through phydrus (scripts 31, 36, 36b).

Source: the Phydrus-optimised HYDRUS-1D code, https://github.com/phydrus/source_code (LGPL-3.0). It is downloaded,
not redistributed here. Compilation needs gfortran and make (see
https://phydrus.readthedocs.io/en/latest/getting_started/compilation.html).

Output: $GEODERMA_DATA/hydrus_src/source_code-main/hydrus (the executable that 31_hydrus.py expects)
Run:    python analysis/00_build_hydrus.py
"""

from __future__ import annotations

import io
import os
import shutil
import subprocess
import zipfile
from pathlib import Path

import requests

DATA = Path(os.environ.get("GEODERMA_DATA", Path.home() / "Data" / "geoderma-smap"))
URL = "https://github.com/phydrus/source_code/archive/refs/heads/main.zip"


def main() -> None:
    dest = DATA / "hydrus_src"
    src = dest / "source_code-main"
    if (src / "hydrus").exists():
        print("already built:", src / "hydrus")
        return
    dest.mkdir(parents=True, exist_ok=True)
    r = requests.get(URL, timeout=300)
    r.raise_for_status()
    zipfile.ZipFile(io.BytesIO(r.content)).extractall(dest)
    fc = shutil.which("gfortran")
    if fc is None:
        raise SystemExit("gfortran not found: install it (e.g. brew install gcc, or apt install gfortran)")
    subprocess.run(["make", f"CC={fc}"], cwd=src, check=True)
    print("built:", src / "hydrus")


if __name__ == "__main__":
    main()
