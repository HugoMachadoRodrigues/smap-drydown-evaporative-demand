"""Part A (DML average effects) of 29 only, k_wet_all, on the whole-cell sample. Output: data/processed/dml_v5.csv"""
import importlib.util
from pathlib import Path
import numpy as np, pandas as pd
s = importlib.util.spec_from_file_location("m29", Path(__file__).with_name("29_causal_forest.py")); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
d = m.data(); d = d[d.k_wet_all > 0]; g, blk = d.fe1.to_numpy(), d.blk2.to_numpy()
Y = m.wdemean(np.log(d.k_wet_all.to_numpy()), g); T = m.wdemean((d.f_stable_crop - d.f_stable_grass).to_numpy(), g)
out, _ = m.part_a(Y, T, d, blk); pd.DataFrame(out).to_csv(m.PROC / "dml_v5.csv", index=False, float_format="%.4f")
