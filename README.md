# Cropland–grassland contrasts in SMAP soil-moisture drydowns

Code and author-generated results for:

> Rodrigues, H. Cropland–grassland contrasts in satellite soil-moisture drydowns vary with evaporative demand and crop
> type and are not a direct measure of soil structure. Manuscript in preparation for *Geoderma*.

The repository contains **no third-party data**. Every input dataset is public and is downloaded by the scripts
from its original provider (table below), so the full analysis can be rebuilt from scratch. The `results/` folder
holds only quantities produced by the author: model estimates, bootstrap and permutation summaries, and the
HYDRUS-1D simulation outputs.

## Repository layout

| Folder | Contents |
|---|---|
| `analysis/` | All scripts, numbered in the order in which they run. Each script's docstring states its inputs, outputs and command. |
| `results/` | Author-generated results behind every table and figure (see the map below). |
| `figures/` | Figures 1–7 of the manuscript (PNG and PDF). |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata. |
| `data/processed/` | Empty in the repository. The scripts write their intermediate and final tables here. |

Large intermediate files (the downloaded data, SMAP cube, drydown pairs and caches) go to the folder named by the
environment variable `GEODERMA_DATA`. It defaults to `~/Data/geoderma-smap` and needs about 20 GB.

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
| Fig. 1 (study design) | `42_figures.py 1` | needs the processed cell data (rebuilt by the pipeline) |
| Fig. 2 (sample-wide contrast, permutation, dose–response) | `43_figures_revision.py 2`; permutations from `41_figure_data.py B` | `revision_estimates.csv`, `fig_placebo_draws.csv` |
| Fig. 3 (checks) | `43_figures_revision.py 3` | `revision_estimates.csv`, `grass_subclasses.csv`, `revision_secondary.csv` |
| Fig. 4 (crop calendar, climate) | `43_figures_revision.py 4` | `revision_estimates.csv`, `revision_secondary.csv` |
| Fig. 5 (evaporative demand) | `43_figures_revision.py 5` | `modification.csv`, `revision_estimates.csv`, `revision_secondary.csv` |
| Fig. 6 (MODIS LST trajectories) | `43_figures_revision.py 6` | `fig_lst_trajectory_balanced.csv`, `revision_secondary.csv` |
| Fig. 7 (HYDRUS-1D) | `43_figures_revision.py 7` | `hydrus_rev_runs.csv`, `hydrus_rev_contrasts.csv` |

The shared estimator for all SMAP contrasts is `analysis/fe_common.py`. It regresses ln k on T = f_crop − f_grass
with soil and climate covariates and 1° block fixed effects, and draws 2,000 bootstrap samples of 2° blocks
(seed 20261113).

### Quick check: redraw Figs. 2–7 and the HYDRUS-1D table from the published results

This needs no downloads. It takes a few minutes.

```bash
pip install -r requirements.txt
cp results/* data/processed/
python analysis/36b_hydrus_postchange.py      # rebuilds hydrus_rev_table5.csv and hydrus_rev_fixedpairs.csv
python analysis/43_figures_revision.py        # redraws figures/fig2_…fig7_*.png|pdf
```

## Input data: sources and how they are obtained

None of these files is redistributed here. The script listed in the last column downloads each one.

| Data | Provider | Obtained by |
|---|---|---|
| SMAP L3 enhanced 9 km soil moisture, SPL3SMP_E v006 (AM and PM; brightness temperatures and SCA retrievals for the checks) | NASA NSIDC DAAC, via Earthdata OPeNDAP | `02b_smap_opendap.py` (needs a free NASA Earthdata login in `~/.netrc`) |
| Cropland Data Layer 2015–2021 | USDA NASS, via Microsoft Planetary Computer (`usda-cdl`) | `01_greatplains_feasibility.py`, `20_crop_types.py`, `35_grass_subclasses.py`, `24_insitu_check.py` |
| EPA Level III ecoregions (Great Plains boundary) | US EPA | `01_greatplains_feasibility.py` |
| MIrAD-US 2017, 250 m irrigated agriculture | USGS ScienceBase item 5db08e84e4b0b0c58b56e04f | `07b_irrigation.py` (`fetch()`) |
| SoilGrids 2.0 sand and clay | ISRIC | `07_cell_covariates.py` |
| PRISM 4 km annual precipitation, mean temperature, maximum VPD | PRISM Climate Group, Oregon State University | `07_cell_covariates.py` |
| Copernicus DEM GLO-90 | ESA, via Microsoft Planetary Computer | `19b_terrain.py` |
| Census of Agriculture 2022 (county tillage practices); TIGER/Line 2022 county boundaries | USDA NASS; US Census Bureau | `22_tillage.py` |
| KSSL laboratory data (NCSS Lab Data Mart) | USDA NRCS Soil Data Access | `10_station_pedons.py`, `14_kssl_ap_contrast.py`, `17_scan_national_anchor.py` |
| SCAN daily soil moisture | USDA NRCS AWDB REST API | `03_stations_download.py`, `17_scan_national_anchor.py` |
| USCRN hourly soil moisture | NOAA NCEI | `03_stations_download.py` |
| MODIS Aqua LST, MYD11A1 v061 | NASA LP DAAC, via Microsoft Planetary Computer | `30a_lst_extract.py` |
| Daymet v4 daily precipitation | ORNL DAAC, via Microsoft Planetary Computer | `30c_daymet_rain.py` |
| NEON DP4.00200.001, DP1.00094.001, DP1.00044.001, DP1.00046.001 | National Ecological Observatory Network API | `32a_neon_download.py` (an optional free NEON token raises the rate limit) |
| HYDRUS-1D 4.08 Fortran source (Phydrus build) | github.com/phydrus/source_code (LGPL-3.0) | `00_build_hydrus.py` (downloads and compiles it with gfortran) |

Please cite the data providers as listed in the manuscript's References.

## Running the full pipeline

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
   - `30b_lst_analysis.py`, `34_revision_sensitivities.py`, `35_grass_subclasses.py`, `46_benchmark.py`,
     `29b_dml_average.py`, `41_figure_data.py B`, `37_revision_secondary.py`, `45_modification.py`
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
   - `42_figures.py 1`
   - `43_figures_revision.py`

Scripts 08 and 09 come from an earlier matched design that the paper does not report. They are kept because 09
writes the per-cell loss rates (`cell_loss_function_conus.csv`) that every later step uses, and 10 reuses functions
from them.

## How to cite

Cite the archived release (see `CITATION.cff`; the Zenodo DOI of the release will be given here) and the manuscript.

## Licence

Code: MIT licence (`LICENSE`). Author-generated results in `results/` and the figures: CC BY 4.0 (`results/LICENSE.txt`). The input data
remain under their providers' terms. They are not included here.
