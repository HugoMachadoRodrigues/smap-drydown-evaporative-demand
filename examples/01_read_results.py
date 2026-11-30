"""Example 1: read the published estimates and print the main table (no downloads, only pandas).

Run from the repository root: python examples/01_read_results.py
"""
from pathlib import Path

import pandas as pd

results = Path(__file__).resolve().parents[1] / "results"
mod = pd.read_csv(results / "modification.csv")
v = mod[mod.section == "V"].set_index("quantity")

rows = {}
for source in ("DCA main", "SCA-H", "SCA-V", "TB-V", "TB-H"):
    rows[source] = {t: "{est:.2f} ({ci_lo:.2f}-{ci_hi:.2f})".format(**v.loc[f"{source}, VPD {t}"]) for t in ("low", "mid", "high")}
print("Wet-stage loss rate, cropland / grassland, by tercile of vapour pressure deficit\n")
print(pd.DataFrame(rows).T.to_string())

b = pd.read_csv(results / "benchmark_contrast.csv").iloc[0]
print(f"\nStructural benchmark (compaction alone): {b.benchmark:.3f} ({b.bench_lo:.3f}-{b.bench_hi:.3f})")
