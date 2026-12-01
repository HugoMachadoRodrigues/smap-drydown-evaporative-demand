# Reproduce the analysis

[← README](../README.md) · [Scripts](SCRIPTS.md) · [Data sources](DATA_SOURCES.md) · [Data dictionary](DATA_DICTIONARY.md)

Three levels, from minutes to days.

## 1. Read the results (seconds)

```bash
python examples/01_read_results.py
```

## 2. Redraw Figs. 2–7 and the HYDRUS-1D table from the published results

This needs no downloads. It takes a few minutes. Fig. 1 is not redrawn here because it needs the processed cell data, and Fig. 2c is drawn without the number of cells per bin for the same reason.

```bash
pip install -r requirements.txt
cp results/* data/processed/
python analysis/36b_hydrus_postchange.py      # rebuilds hydrus_rev_table5.csv and hydrus_rev_fixedpairs.csv
python analysis/50_figures.py 2 3 4 5 6 7     # redraws figures/fig2_…fig7_*.png|pdf
```


## 3. Run the full pipeline (days)

Needs about 20 GB, a free [NASA Earthdata login](https://urs.earthdata.nasa.gov/) in `~/.netrc` and, for HYDRUS-1D, `gfortran` and `make`.

The analysis used Python 3.12. The package versions are in `requirements.txt`. HYDRUS-1D also needs `gfortran`
and `make`.

```bash
pip install -r requirements.txt
export GEODERMA_DATA=~/Data/geoderma-smap        # or any folder with ~20 GB free
```

Run the scripts in this order from the repository root. `REGION=conus` selects the conterminous US. Without it the
scripts use the Great Plains window that the station analyses need.

1. **SMAP cells, CONUS**
   - `REGION=conus python analysis/01_greatplains_feasibility.py`: stable cropland and grassland shares per 9 km cell (CDL).
   - Download SMAP:
     - `REGION=conus python analysis/02b_smap_opendap.py` (AM);
     - `REGION=conus SMAP_PASS=PM python analysis/02b_smap_opendap.py` (PM);
     - `REGION=conus SMAP_EXTRA=1 python analysis/02b_smap_opendap.py` (brightness temperatures and alternative retrievals).
   - `REGION=conus python analysis/04_smap_cube.py`, then `05_drydowns.py`, `07_cell_covariates.py`, `07b_irrigation.py`, `08_matching.py --no-irrigated` and `09_loss_function.py`, all with `REGION=conus`.
2. **Stations and the structural benchmark** (default region):
   - `01_greatplains_feasibility.py` (Great Plains boundary)
   - `03_stations_download.py`
   - `06_station_drydowns.py`
   - `10_station_pedons.py`
   - `14_kssl_ap_contrast.py`
   - `17_scan_national_anchor.py`
3. **Within-block sample and cell attributes:**
   - `19_why_faster.py` (candidate sample of 15,119 cells, with shares conditional on the classified pixels; `44` below restricts it)
   - `19b_terrain.py`, then `19_why_faster.py` again so that the terrain covariates are included
   - `20_crop_types.py`
   - `21_stage_demand.py`
   - `22_tillage.py`
   - `25_retrieval_check.py`
4. **LST, rain and pairs (extracted for the 15,119 candidate cells):**
   - `30a_lst_extract.py`
   - `30c_daymet_rain.py`
   - `33_pairs_detail.py`
5. **Final sample and estimates:**
   - `44_sample_whole_cell.py` (whole-cell shares; 12,179 cells). Run it once, after steps 3 and 4.
   - `48_cdl_valid_area.py` (area with valid CDL data, for the 33–40 km kernels)
   - `35_grass_subclasses.py`, then `34_revision_sensitivities.py` (its part F reads the table that 35 writes)
   - `46_benchmark.py`, then `29b_dml_average.py`, `41_figure_data.py B`, `30b_lst_analysis.py`,
     `37_revision_secondary.py`, `45_modification.py` (reads the benchmark draws of 46) and `47_block_summary.py`
   - `run_estimates.py` runs these one at a time, skips finished steps and retries failures. Keep the working copy in a
     local folder, not in a synchronised one.
6. **In-situ and NEON:**
   - `24_insitu_check.py`
   - `32a_neon_download.py`
   - `32b_neon_pairs.py`
7. **HYDRUS-1D:**
   - `00_build_hydrus.py`
   - `36_hydrus_revision.py` (6,600 runs; several hours)
   - `36b_hydrus_postchange.py`
8. **Figures:**
   - `41_figure_data.py B` (permutation draws, if not run in step 5)
   - `50_figures.py`

Scripts 08 and 09 come from an earlier matched design that the paper does not report. They are kept because 09
writes the per-cell loss rates (`cell_loss_function_conus.csv`) that every later step uses, and 10 reuses functions
from them.


## Where each table and figure comes from

| Manuscript item | Script | Result file(s) in `results/` |
|---|---|---|
| Sample: 12,179 cells in 187 one-degree blocks, shares as fractions of the whole cell | `44_sample_whole_cell.py` | (rebuilt by the pipeline) |
| Structural benchmark 0.950 (0.903–1.002) and its contrast with SMAP | `46_benchmark.py` (from `14_kssl_ap_contrast.py`, `17_scan_national_anchor.py`) | `benchmark_contrast.csv`, `kssl_ap_contrast.csv`, `scan_national_anchor.csv` |
| Table 1 (HYDRUS-1D scenarios and parameter ranges) | `36_hydrus_revision.py` (`draw()`), `31_hydrus.py` (soils, column) | — (defined in the code) |
| Table 2 (sample-wide ratio and checks; includes the conditional-denominator sensitivity) | `34_revision_sensitivities.py`, `35_grass_subclasses.py`, `37_revision_secondary.py`, `29b_dml_average.py` | `revision_estimates.csv`, `grass_subclasses.csv`, `revision_secondary.csv`, `dml_v5.csv` |
| Drydown-sampling characteristics (Section 4.2) | `34_revision_sensitivities.py` | `revision_levels.csv` |
| Residual spatial correlation (Section 3.3) | `34_revision_sensitivities.py` | `revision_residual_correlation.csv` |
| Table 3 and Section 4.4 (VPD terciles by source, region, shrubland, number of pairs, realised contrasts) | `45_modification.py` | `modification.csv` |
| Table 4 (crop type × season) and monthly bands | `34_revision_sensitivities.py` | `revision_estimates.csv` (rows "… vs grassland only"; the reference is grassland/pasture) |
| Table 5 (MODIS LST after rain, common sample) | `37_revision_secondary.py` (part B2) | `revision_secondary.csv` (section `lst_common`) |
| In-situ check (SCAN; SCAN and USCRN with climate only) | `24_insitu_check.py` | `insitu_check.csv` |
| NEON eddy-covariance and sensor pairs | `32a_neon_download.py`, `32b_neon_pairs.py` | `neon_pairs.csv` |
| Table 6 (HYDRUS-1D post-change k, day 0–1 loss) | `36_hydrus_revision.py`, `36b_hydrus_postchange.py` | `hydrus_rev_table5.csv` (file name of an earlier table number), `hydrus_rev_fixedpairs.csv`, `hydrus_rev_summary.csv` |
| HYDRUS-1D runs (6,600) and daily 0–5 cm θ at 06:00 | `36_hydrus_revision.py` | `hydrus_rev_runs.csv`, `hydrus_rev_contrasts.csv`, `hydrus_rev_daily_theta05.npz` |
| Fig. 1 (study design) | `50_figures.py 1` | needs the processed cell data and the downloads (rebuilt by the pipeline) |
| Fig. 2 (sample-wide contrast, permutation, dose–response) | `50_figures.py 2`; permutations from `41_figure_data.py B` | `revision_estimates.csv`, `fig_placebo_draws.csv` |
| Fig. 3 (checks) | `50_figures.py 3` | `revision_estimates.csv`, `grass_subclasses.csv`, `revision_secondary.csv` |
| Fig. 4 (crop calendar, climate) | `50_figures.py 4` | `revision_estimates.csv`, `revision_secondary.csv` |
| Fig. 5 (evaporative demand) | `50_figures.py 5` | `modification.csv`, `revision_estimates.csv`, `revision_secondary.csv` |
| Fig. 6 (MODIS LST trajectories) | `50_figures.py 6` | `fig_lst_trajectory_balanced.csv`, `revision_secondary.csv` |
| Fig. 7 (HYDRUS-1D) | `50_figures.py 7` | `hydrus_rev_runs.csv`, `hydrus_rev_contrasts.csv` |


The shared estimator for all SMAP contrasts is `analysis/fe_common.py`. It regresses ln k on T = f_crop − f_grass
with soil and climate covariates and 1° block fixed effects, and draws 2,000 bootstrap samples of 2° blocks
(seed 20261113).

