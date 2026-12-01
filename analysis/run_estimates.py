"""Resumable, low-priority runner: one step at a time, retries, a local log per attempt, and a check of each
step's output file. Re-running skips finished steps. Work in a local folder, never in a synced one.
Run: python analysis/run_estimates.py [--list] [step ...]   (naming steps redoes them)"""
import os, subprocess, sys, time
from pathlib import Path
import pandas as pd
A = Path(__file__).resolve().parent; W = A.parent; LOG = W / "logs"; PROC = W / "data" / "processed"; LOG.mkdir(exist_ok=True)
assert "CloudStorage" not in str(W), "run from a local folder, not from OneDrive"
def rows(f, n, col=None, vals=()):
    d = pd.read_csv(PROC / f); return len(d) >= n and (col is None or set(vals) <= set(d[col].astype(str)))
STEPS = {  # name: (command, check of the output)
    "44": (["44_sample_whole_cell.py"], lambda: rows("why_faster_cells_classified_denominator.csv", 15119) and rows("why_faster_cells.csv", 12179) and "fc_stable_crop" in pd.read_csv(PROC / "why_faster_cells.csv", nrows=1)),
    "48": (["48_cdl_valid_area.py"], lambda: rows("cdl_valid_share.csv", 90000)),
    "35": (["35_grass_subclasses.py"], lambda: rows("grass_subclasses.csv", 6)),
    "34": (["34_revision_sensitivities.py"], lambda: rows("revision_estimates.csv", 100, "section", list("ABCDEF"))),
    "46": (["46_benchmark.py"], lambda: rows("benchmark_contrast.csv", 2)),
    "29b": (["29b_dml_average.py"], lambda: rows("dml_v5.csv", 4)),
    "41B": (["41_figure_data.py", "B"], lambda: rows("fig_placebo_draws.csv", 1000)),
    "30b": (["30b_lst_analysis.py"], lambda: rows("cell_lst_conus.csv", 12179) and rows("lst_contrast.csv", 10)),
    "37": (["37_revision_secondary.py", "A", "B", "B2", "D"], lambda: rows("revision_secondary.csv", 80, "section", ["retrieval", "lst", "lst_common", "variants"])),
    "37C": (["37_revision_secondary.py", "C"], lambda: rows("fig_lst_trajectory_balanced.csv", 20)),
    "45": (["45_modification.py"], lambda: rows("modification.csv", 150, "section", list("VRMNCSB"))),
    "47": (["47_block_summary.py"], lambda: (W / "results" / "block_summary.csv").exists()),
    "36b": (["36b_hydrus_postchange.py"], lambda: rows("hydrus_rev_table5.csv", 40)),
}
def good(s):
    try: return bool(STEPS[s][1]())
    except Exception as e: return False
def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    env = dict(os.environ, OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    for s in args or STEPS:
        if "--list" in sys.argv or (not args and good(s)):
            print(f"{s:5s} {'ok' if good(s) else 'MISSING'}", flush=True); continue
        for k in range(3):
            lf = LOG / f"{s}_try{k + 1}.log"; t = time.time()
            with open(lf, "w") as fh:
                rc = subprocess.run(["nice", "-n", "10", sys.executable, "-u", *STEPS[s][0]], cwd=A, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
            print(f"{s:5s} try {k + 1}: exit {rc}, output {'ok' if good(s) else 'BAD'}, {time.time() - t:.0f} s", flush=True)
            if rc == 0 and good(s): break
            time.sleep(20)
        else: sys.exit(f"{s} failed 3 times; see {LOG}")
if __name__ == "__main__": main()
