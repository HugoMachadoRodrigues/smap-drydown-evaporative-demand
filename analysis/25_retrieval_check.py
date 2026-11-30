"""Is the faster wet-stage loss over cropland an artefact of the SMAP retrieval (vegetation and roughness
parameters by land cover)? Repeat the k_wet crop/grass contrast (18 design) with:
    sm_scah, sm_scav   the single-channel H and V retrievals (different vegetation treatment than DCA)
    tbv, tbh           the AM brightness temperatures themselves (no retrieval): wetness w = TB_dry - TB (K),
                       TB_dry = 99th percentile of the cell's TB; drying = rising TB
Same drydown rules as 05 (wetting >= 2% of the cell's dynamic range ... scaled: for TB, a wetting is a
drop >= 4 K and the noise tolerance 2 K; for soil moisture 0.02 / 0.01 m3/m3), the same loss function as 09
(k = loss / w in the wet band, w_rel > 0.7; early pairs = first pair day 0-1 after the wetting).
Valid days: quality flag bit 0 clear for SCA; for TB, the DCA-valid days of the main cube (temperature and
freeze filters of 04).

Outputs: $GEODERMA_DATA/smap_extra_sample.npz, data/processed/retrieval_check.csv
Run:     python analysis/25_retrieval_check.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).parent


def load(n, f):
    s = importlib.util.spec_from_file_location(n, HERE / f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


m19 = load("m19", "19_why_faster.py")
PROC, DATA = m19.PROC, m19.DATA
SRC = DATA / "smap_dap_conus_extra"
G = "Soil_Moisture_Retrieval_Data_AM"


def extract(d: pd.DataFrame) -> dict:
    f = DATA / "smap_extra_sample.npz"
    if f.exists():
        z = np.load(f); return {k: z[k] for k in z.files}
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    r = (d.row - idx["row0"]).to_numpy(int); c = (d.col - idx["col0"]).to_numpy(int)
    main = np.load(DATA / "smap_cube_conus.npz")
    dates = main["dates"]
    files = {fn.name.split("_")[5]: fn for fn in sorted(SRC.rglob("*.nc4"))}
    out = {k: np.full((len(dates), len(d)), np.nan, np.float32) for k in ("tbv", "tbh", "scah", "scav")}
    for i, day in enumerate(dates):
        fn = files.get(str(day).replace("-", ""))
        if fn is None:
            continue
        with h5py.File(fn) as h:
            g = h[G]
            for k, v in (("tbv", "tb_v_corrected"), ("tbh", "tb_h_corrected")):
                a = g[v][:][r, c].astype(np.float32); out[k][i] = np.where(a > 0, a, np.nan)
            for k, v in (("scah", "soil_moisture_scah"), ("scav", "soil_moisture_scav")):
                a = g[v][:][r, c].astype(np.float32); q = g[f"retrieval_qual_flag_{k}"][:][r, c]
                out[k][i] = np.where(((q & 1) == 0) & (a >= 0.02) & (a <= 0.6), a, np.nan)
        if i % 500 == 0:
            print(f"   {i}/{len(dates)}", flush=True)
    ok = np.isfinite(main["sm_am"][:, r, c].astype(np.float32))  # same window; temperature / freeze filters of 04
    for k in ("tbv", "tbh"):
        out[k] = np.where(ok, out[k], np.nan)
    out["dates"] = dates
    np.savez_compressed(f, **out)
    return out


def events(t, x, up, noise, gap=4, nmin=4, span=4):
    out, i, n = [], 1, len(t)
    while i < n:
        if x[i] - x[i - 1] >= up and t[i] - t[i - 1] <= gap:
            j = i
            while j + 1 < n and t[j + 1] - t[j] <= gap and x[j + 1] - x[j] <= noise:
                j += 1
            if j - i + 1 >= nmin and t[j] - t[i] >= span:
                out.append(np.arange(i, j + 1))
            i = j + 1
        else:
            i += 1
    return out


def kwet(series: np.ndarray, dates, tb: bool) -> pd.DataFrame:
    month = dates.astype("datetime64[M]").astype(int) % 12 + 1
    days = (dates - dates[0]).astype(int)
    up, noise = (4.0, 2.0) if tb else (0.02, 0.01)
    rows = []
    for j in range(series.shape[1]):
        s = series[:, j]; ok = np.isfinite(s)
        if ok.sum() < 100:
            rows.append((np.nan,) * 3); continue
        t, v, mo = days[ok], s[ok], month[ok]
        w = (np.percentile(v, 99) - v) if tb else v  # wetness
        floor = 0.0 if tb else np.percentile(v, 1) - 0.005
        top = np.percentile(w, 95)
        allk, early, late = [], [], []
        for e in events(t, w, up, noise):
            if not 4 <= mo[e[0]] <= 10:
                continue
            for a, b in zip(e[:-1], e[1:]):
                mid = (w[a] + w[b]) / 2
                if (mid - floor) / (top - floor) <= 0.7 or w[b] >= w[a]:
                    continue
                k = (w[a] - w[b]) / (t[b] - t[a]) / max(mid - floor, 0.5 if tb else 0.005)
                allk.append(k); (early if t[a] - t[e[0]] <= 1 else late).append(k)
        f = lambda x, n: float(np.median(x)) if len(x) >= n else np.nan
        rows.append((f(allk, 15), f(early, 8), f(late, 8)))
    return pd.DataFrame(rows, columns=["k_wet", "k_early", "k_late"])


def main() -> None:
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    x = extract(d)
    recs = []
    for name, tb in (("scah", False), ("scav", False), ("tbv", True), ("tbh", True)):
        k = kwet(x[name], x["dates"], tb); k.index = d.index
        k = k.add_prefix(f"{name}_"); d = d.join(k)
        for o in k.columns:
            r = m19.fe(d, o); recs.append({"source": name, **r}); print(recs[-1], flush=True)
    d.filter(regex="^(scah|scav|tbv|tbh)_").to_csv(PROC / "cell_retrieval_check_conus.csv", float_format="%.5f")
    res = pd.DataFrame(recs)
    res.to_csv(PROC / "retrieval_check.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False))


if __name__ == "__main__":
    main()


def baseline_dca() -> pd.DataFrame:
    """DCA (main product) under exactly the same rules as above, for a like-for-like comparison."""
    d = pd.read_csv(PROC / "why_faster_cells.csv").set_index("cell")
    z = np.load(DATA / "smap_cube_conus.npz")
    idx = json.loads((DATA / "smap_dap_conus" / "grid_index.json").read_text())
    s = z["sm_am"][:, (d.row - idx["row0"]).to_numpy(int), (d.col - idx["col0"]).to_numpy(int)].astype(np.float32)
    k = kwet(s, z["dates"], False); k.index = d.index
    d = d.join(k.add_prefix("dca_"))
    res = pd.DataFrame([{"source": "dca", **m19.fe(d, o)} for o in ("dca_k_wet", "dca_k_early", "dca_k_late")])
    old = pd.read_csv(PROC / "retrieval_check.csv")
    pd.concat([res, old[old.source != "dca"]]).to_csv(PROC / "retrieval_check.csv", index=False, float_format="%.4f")
    print(res.round(3).to_string(index=False))
