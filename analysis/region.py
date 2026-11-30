"""Study region switch shared by the SMAP pipeline (01, 02b, 04, 05, 07, 07b, 08, 09).

REGION=greatplains (default): the original Great Plains analysis, original file names.
REGION=conus: the whole conterminous US (extension of 2026-11-11, for power); every output gets
a "_conus" suffix (or its own folder) so the Great Plains results stay untouched.
"""

import os

REGION = os.environ.get("REGION", "greatplains").lower()
CONUS = REGION == "conus"
SFX = "_conus" if CONUS else ""
# lon/lat box of the region (SMAP window, covariate grid)
BOX = (-125.0, 24.3, -66.5, 49.5) if CONUS else (-114.0, 25.0, -89.0, 50.0)
CELLS = "conus_conversion_cells.csv" if CONUS else "greatplains_conversion_cells.csv"
SMAP_DIR = "smap_dap_conus" if CONUS else "smap_dap"
CUBE = "smap_cube_conus.npz" if CONUS else "smap_cube.npz"
