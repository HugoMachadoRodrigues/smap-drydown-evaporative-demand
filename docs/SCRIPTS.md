# Scripts

One line per script, from its docstring; open the file for inputs, outputs and the command. Run order: [`REPRODUCE.md`](REPRODUCE.md).

## SMAP cells and drydowns

| Script | What it does |
|---|---|
| [`region.py`](../analysis/region.py) | Study region switch shared by the SMAP pipeline (01, 02b, 04, 05, 07, 07b, 08, 09). |
| [`01_greatplains_feasibility.py`](../analysis/01_greatplains_feasibility.py) | Feasibility: how much of each SMAP 9 km cell in the Great Plains changed between grassland and cropland during the SMAP era? |
| [`02b_smap_opendap.py`](../analysis/02b_smap_opendap.py) | Download SMAP L3 enhanced 9 km (SPL3SMP_E v006) over the Great Plains through OPeNDAP. |
| [`04_smap_cube.py`](../analysis/04_smap_cube.py) | Stack the daily SMAP L3 enhanced files (02b) into one quality-filtered cube. |
| [`05_drydowns.py`](../analysis/05_drydowns.py) | Identify and fit soil-moisture drydowns in SMAP 9 km cells of the Great Plains. |
| [`07_cell_covariates.py`](../analysis/07_cell_covariates.py) | Soil and climate covariates for every SMAP 9 km cell of the Great Plains, for matching. |
| [`07b_irrigation.py`](../analysis/07b_irrigation.py) | Irrigated fraction of every SMAP 9 km cell, from USGS MIrAD-US 2017 (250 m, 1 = irrigated). |
| [`08_matching.py`](../analysis/08_matching.py) | Matched contrast of drydown time scales between stable cropland and stable grassland cells. |
| [`09_loss_function.py`](../analysis/09_loss_function.py) | Wet-end (drainage-stage) versus dry-end loss rates, cropland against grassland. |

## Pedons, stations and benchmark

| Script | What it does |
|---|---|
| [`03_stations_download.py`](../analysis/03_stations_download.py) | Download in-situ soil moisture from stations inside the EPA Level I Great Plains, 2015-2026. |
| [`06_station_drydowns.py`](../analysis/06_station_drydowns.py) | Drydowns at the in-situ stations (5 cm), with the same rules and fit as the SMAP cells (05). |
| [`10_station_pedons.py`](../analysis/10_station_pedons.py) | Station anchor: KSSL lab properties of the SCAN pedons and the wet/dry loss rates at each station. |
| [`14_kssl_ap_contrast.py`](../analysis/14_kssl_ap_contrast.py) | Expected cultivation effect on near-surface air-filled porosity, from KSSL pedons of the Great Plains. |
| [`17_scan_national_anchor.py`](../analysis/17_scan_national_anchor.py) | Station anchor with enough power: all CONUS SCAN stations with a KSSL pedon, climate controlled. |
| [`46_benchmark.py`](../analysis/46_benchmark.py) | Structural benchmark with pedon and station uncertainty, and the direct contrast with SMAP on the log scale. |

## Sample, cell attributes and pairs

| Script | What it does |
|---|---|
| [`19_why_faster.py`](../analysis/19_why_faster.py) | Why does cropland lose wet-stage water faster than grassland at 9 km (18)? Diagnostics. |
| [`19b_terrain.py`](../analysis/19b_terrain.py) | Terrain of the 9 km cells in the local FE sample (19): mean slope and relief from Copernicus DEM 90 m. |
| [`20_crop_types.py`](../analysis/20_crop_types.py) | Crop-type phase test: does each crop dry faster when its soil is bare? |
| [`21_stage_demand.py`](../analysis/21_stage_demand.py) | Two more checks of the surface-drying explanation for the faster 9 km crop loss (18-20). |
| [`22_tillage.py`](../analysis/22_tillage.py) | Does residue-retaining tillage weaken the faster 9 km wet-stage loss over cropland? |
| [`25_retrieval_check.py`](../analysis/25_retrieval_check.py) | Is the faster wet-stage loss over cropland an artefact of the SMAP retrieval (vegetation and roughness parameters by land cover)? Repeat the k_wet crop/grass contrast (18 design) with: sm_scah, sm_scav the single-channel H and V retrievals (different vegetation treatment than DCA) tbv, tbh the AM brightness temperatures themselves (no retrieval): wetness w = TB_dry - TB (K), TB_dry = 99th percentile of the cell's TB; drying = rising TB Same drydown rules as 05 (wetting >= 2% of the cell's dynamic range ... scaled: for TB, a wetting is a drop >= 4 K and the noise tolerance 2 K; for soil moisture 0.02 / 0.01 m3/m3), the same loss function as 09 (k = loss / w in the wet band, w_rel > 0.7; early pairs = first pair day 0-1 after the wetting). Valid days: quality flag bit 0 clear for SCA; for TB, the DCA-valid days of the main cube (temperature and freeze filters of 04). |
| [`33_pairs_detail.py`](../analysis/33_pairs_detail.py) | Pair-level drydown table with timing, for the pre-submission sensitivities (34). |
| [`44_sample_whole_cell.py`](../analysis/44_sample_whole_cell.py) | Land-cover shares as fractions of the whole 9 km cell, and the within-block sample that follows. |
| [`48_cdl_valid_area.py`](../analysis/48_cdl_valid_area.py) | Share of every EASE2 9 km cell with valid CDL data, from the 240 m tile caches of 20 (2017, 2019, 2021). |

## Rain and land surface temperature

| Script | What it does |
|---|---|
| [`30a_lst_extract.py`](../analysis/30a_lst_extract.py) | Extract Aqua MODIS daytime land surface temperature (MYD11A1 v061, ~13:30 local, 1 km) for the 15,119 cells of the local FE sample, Apr-Oct 2015-2021 (the CDL years of the crop-type analysis). |
| [`30b_lst_analysis.py`](../analysis/30b_lst_analysis.py) | Independent (thermal, non-microwave) check: after rain, does cropland surface warm back faster than grassland? |
| [`30c_daymet_rain.py`](../analysis/30c_daymet_rain.py) | Daily precipitation for the 15,119 cells of the local FE sample (rain screening of the LST windows in 30b). |

## Estimates

| Script | What it does |
|---|---|
| [`fe_common.py`](../analysis/fe_common.py) | Canonical within-block estimator and spatial block bootstrap, shared by 33-36 (pre-submission revision). |
| [`29_causal_forest.py`](../analysis/29_causal_forest.py) | Heterogeneity of the cultivation signature: double machine learning (DML) and a causal forest. |
| [`29b_dml_average.py`](../analysis/29b_dml_average.py) | Part A (DML average effects) of 29 only, k_wet_all, on the whole-cell sample. Output: data/processed/dml_v5.csv |
| [`34_revision_sensitivities.py`](../analysis/34_revision_sensitivities.py) | Pre-submission revision: one estimator, one bootstrap, and the sensitivity analyses of the manuscript. |
| [`35_grass_subclasses.py`](../analysis/35_grass_subclasses.py) | Grassland comparator by CDL class (pre-submission revision). |
| [`37_revision_secondary.py`](../analysis/37_revision_secondary.py) | Secondary checks re-estimated with the canonical estimator of fe_common (pre-submission revision, step 4). |
| [`45_modification.py`](../analysis/45_modification.py) | Where the wet-stage contrast comes from (evaporative demand, region, shrubland, number of pairs) and whether the other retrievals, the brightness temperatures and MODIS LST show the same pattern. |
| [`47_block_summary.py`](../analysis/47_block_summary.py) | Means per 1 degree block of the sample: cells, maximum VPD, stable cropland and grassland shares, shrubland share. |
| [`run_estimates.py`](../analysis/run_estimates.py) | Resumable, low-priority runner: one step at a time, retries, a local log per attempt, and a check of each step's output file. Re-running skips finished steps. Work in a local folder, never in a synced one. Run: python analysis/run_estimates.py [--list] [step ...] (naming steps redoes them) |

## In-situ and NEON

| Script | What it does |
|---|---|
| [`24_insitu_check.py`](../analysis/24_insitu_check.py) | In-situ check of the 9 km result: do 5 cm sensors under cropland lose wet-stage water faster than under grassland, and is the excess in the first days after rain? |
| [`32a_neon_download.py`](../analysis/32a_neon_download.py) | NEON crop vs grass pairs: eddy-covariance fluxes, near-surface soil moisture and precipitation, Apr-Oct. |
| [`32b_neon_pairs.py`](../analysis/32b_neon_pairs.py) | NEON crop vs grass pairs: near-surface drydowns and post-rain evaporative fraction (independent of SMAP). |

## HYDRUS-1D

| Script | What it does |
|---|---|
| [`00_build_hydrus.py`](../analysis/00_build_hydrus.py) | Download and compile the HYDRUS-1D 4.08 Fortran source used through phydrus (scripts 31, 36, 36b). |
| [`31_hydrus.py`](../analysis/31_hydrus.py) | Can tillage make the top 5 cm dry faster while the profile drains slower? HYDRUS-1D scenarios. |
| [`36_hydrus_revision.py`](../analysis/36_hydrus_revision.py) | HYDRUS-1D scenarios, revised after the pre-submission review: does seasonal soil exposure make the top 5 cm lose wet-stage water faster, and how does that compare with the structural (compaction) counterfactual of the pedons? |
| [`36b_hydrus_postchange.py`](../analysis/36b_hydrus_postchange.py) | HYDRUS-1D post-change checks from the saved 06:00 series of 36 (pre-submission revision, second round). |

## Figures

| Script | What it does |
|---|---|
| [`41_figure_data.py`](../analysis/41_figure_data.py) | Data behind the explanatory figures (trajectories instead of single numbers). |
| [`51_figure_data.py`](../analysis/51_figure_data.py) | Data behind Figs. 3, 4, 8, 9 and 13 of the article (descriptive summaries and influence; run after 44-47). |
| [`52_figures.py`](../analysis/52_figures.py) | Figures of the article: 1 concept, 2 design, 3 setting, 4 benchmark, 5 average contrast, 6 checks, 7 evaporative demand, 8 composite drydowns, 9 influence and moderators, 10 crop calendar, 11 LST, 12 in-situ records, 13 HYDRUS-1D, and the graphical abstract (0). Values come from the canonical estimates and from the data of 51_figure_data.py; nothing is estimated here except the percentiles of the HYDRUS-1D ensemble and the example drydown. |
| [`50_figures.py`](../analysis/50_figures.py) | Earlier figure set, replaced by 52_figures.py, which still uses its helpers and its panels of the study design, the average contrast, the checks and the LST. |
| [`42_figures.py`](../analysis/42_figures.py) | Earlier figures of the manuscript, replaced by 50_figures.py, which still uses the Fig. 1 helpers of this script. |
| [`43_figures_revision.py`](../analysis/43_figures_revision.py) | Earlier Figures 2-7 of the manuscript, from the canonical estimates only (replaced by 50_figures.py). |
