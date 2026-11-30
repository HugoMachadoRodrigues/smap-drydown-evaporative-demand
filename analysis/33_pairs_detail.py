"""Pair-level drydown table with timing, for the pre-submission sensitivities (34).

Re-derives the drydowns of 05 (same rules: wetting >= 0.02 m3/m3 within <= 4 days, continuation while each next
observation is <= 0.01 wetter and <= 4 days later, >= 4 observations spanning >= 4 days) for the 15,119 cells of the
local FE sample (why_faster_cells.csv), and keeps, for every consecutive pair inside a drydown:
    cell, ev (event number in the cell), t_prev (last observation before the wetting), t0 (wetting observation),
    ta, tb (pair observation days), th_a, th_b (m3/m3), j (pair position in the drydown, 0 = first), month (of t0)
Days are integer offsets from day0 (stored in the file metadata column 'day0' as an ISO date string).

Output: $GEODERMA_DATA/pairs_detail_conus.parquet
Run:    python analysis/33_pairs_detail.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("m05", HERE / "05_drydowns.py")
m05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m05)
PROC, DATA = m05.PROC, m05.DATA


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    z = np.load(DATA / "smap_cube_conus.npz")
    dates, row0, col0 = z["dates"], int(z["row0"]), int(z["col0"])
    month = dates.astype("datetime64[M]").astype(int) % 12 + 1
    days = (dates - dates[0]).astype(int)
    r = (d["row"] - row0).to_numpy(int); c = (d["col"] - col0).to_numpy(int)
    sm = z["sm_am"][:, r, c].astype(np.float32)
    rows = []
    for jcell, cell in enumerate(d.index):
        s = sm[:, jcell]; ok = np.isfinite(s)
        t, th, mo = days[ok], s[ok], month[ok]
        for ev, e in enumerate(m05.events_for(t, th, None, None)):
            a, b = e[:-1], e[1:]
            n = a.size
            rows.append(np.column_stack([np.full(n, cell), np.full(n, ev), np.full(n, t[e[0] - 1]), np.full(n, t[e[0]]),
                                         t[a], t[b], th[a], th[b], np.arange(n), np.full(n, mo[e[0]])]))
        if jcell % 3000 == 0:
            print(f"{jcell:,}/{len(d):,}", flush=True)
    cols = ["cell", "ev", "t_prev", "t0", "ta", "tb", "th_a", "th_b", "j", "month"]
    p = pd.DataFrame(np.vstack(rows), columns=cols)
    p = p.astype({k: np.int32 for k in ["ev", "t_prev", "t0", "ta", "tb", "j"]} | {"cell": np.int64, "month": np.int8,
                                                                                  "th_a": np.float32, "th_b": np.float32})
    p["day0"] = str(dates[0].astype("datetime64[D]"))
    p.to_parquet(DATA / "pairs_detail_conus.parquet", index=False)
    print(f"{len(p):,} pairs, {p.groupby('cell').ev.nunique().sum():,} drydowns, day0 {p.day0.iat[0]}")


if __name__ == "__main__":
    main()
