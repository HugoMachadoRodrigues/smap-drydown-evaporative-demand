# Data dictionary of `results/`

[← README](../README.md) · [Tables](TABLES.md) · [Reproduce](REPRODUCE.md)

**Conventions.** A *ratio* compares a cell entirely under cropland with a cell entirely under grassland of the same 1° block; above 1 means cropland loses water faster. `ci_lo`, `ci_hi`: 95% percentile interval from 2,000 bootstrap samples of 2° blocks. `cells`, `fe_blocks`, `boot_blocks`: 9 km cells, 1° blocks and bootstrap blocks in the fit.

| File | Content | Main columns | Used in |
|---|---|---|---|
| `revision_estimates.csv` | Sample-wide ratios and checks, by `section` (A headline, B rate, C timing, D rain and period, E support and denominator, F crop types) | `quantity`, `ratio`, `ci_lo`, `ci_hi`; `sim_lo`, `sim_hi`: simultaneous band over crop × month | Tables 2, 4; Figs. 2–4 |
| `grass_subclasses.csv` | Cropland, hay and shrubland against grassland/pasture alone | `quantity`, `ratio` | Table 2; Fig. 3 |
| `revision_secondary.csv` | Retrievals, analysis variants, VPD and temperature terciles (`est` is a ratio) and LST contrasts (`est` is a difference, K or K d⁻¹); see `scale` | `section`, `quantity`, `scale`, `est` | Tables 2, 5; Figs. 3–6 |
| `modification.csv` | Where the contrast comes from: `V` VPD terciles, `R` region, `M` interactions, `N` number of pairs, `C` comparator and crop types, `S` realised contrasts, `B` against the benchmark. `kind`: `ratio`, `diff` or `value` | `section`, `quantity`, `kind`, `est`, `note` | Table 3; Fig. 5 |
| `block_summary.csv` | Means per 1° block: cells, maximum VPD (hPa), stable cropland and grassland shares, shrubland share | `lat0`, `lon0` (south-west corner), `cells`, `vpdmax` | README map |
| `benchmark_contrast.csv` | Structural benchmark: pedon contrast `d_air` (m³ m⁻³), station `slope`, `benchmark` with `bench_lo`–`bench_hi`, and SMAP against it (`ratio`, `z`, `p_boot`) | one row per pedon set | Fig. 2 |
| `kssl_ap_contrast.csv` | Ap minus A contrasts of air-filled porosity, bulk density and organic carbon in KSSL pedons | `variable`, `method`, `ap_minus_a` | benchmark |
| `scan_national_anchor.csv` | Station correlations and slopes of the loss rate on soil properties | `region`, `soil`, `climate_control`, `stat`, `value` | benchmark |
| `dml_v5.csv` | Double machine learning average effects by covariate set | `term`, `est` | Table 2 |
| `revision_levels.csv` | Crop − grass differences in drydown sampling | `quantity`, `diff`, `mean` | Section 4.2 |
| `revision_residual_correlation.csv` | Correlation of model residuals by distance | `dist_lo_km`, `dist_hi_km`, `corr` | Section 3.3 |
| `fig_placebo_draws.csv` | 1,000 within-block permutations of the cropland share | `ratio`, `observed` | Fig. 2b |
| `fig_lst_trajectory_balanced.csv` | Change in relative LST since day 0, crop − grass (K), balanced cohorts | `kind`, `season`, `cohort_K`, `day`, `est` | Fig. 6 |
| `insitu_check.csv` | SCAN and USCRN 5 cm sensors, cropland / grassland | `outcome`, `controls`, `n_crop`, `n_grass`, `ratio` | Section 4.7 |
| `neon_pairs.csv` | NEON tower and sensor contrasts | `pair`, `season`, `metric`, `est` | Section 4.7 |
| `hydrus_rev_runs.csv` | 6,600 HYDRUS-1D runs: parameters, loss rates, 0–5 cm water balance (mm). `draw` 0 is the central case | `season`, `scn`, `hist`, `soil`, `draw` | Fig. 7 |
| `hydrus_rev_contrasts.csv` | Log ratios (`lr_`) and differences (`d_`) to the grassland run of the same draw | `scn`, `hist`, `soil`, `draw` | Fig. 7 |
| `hydrus_rev_summary.csv`, `hydrus_rev_fixedpairs.csv`, `hydrus_rev_table5.csv` | Ensemble summaries over the 99 random draws (the last one feeds Table 6) | `median`, `p05`, `p95` | Table 6 |
| `hydrus_rev_daily_theta05.npz` | 0–5 cm water content at 06:00, days 30–130, one array per run | keys `d<draw>_<soil>_<season>_<scenario>_<r or c>` | Table 6 |

**HYDRUS-1D scenario codes.** `G` grassland; `B0` strictly bare; `Bs` sparse cover; `Hc` compacted Ap under grass; `H` loosened Ap under grass; `Bc` compacted Ap, bare; `CT0` tilled Ap, bare; `NT` no-till with residue; `CS` summer row crop; `SB`, `SBt` autumn stubble, without and with a tillage pass. History: `realistic` (own cover during spin-up) or `controlled` (grass spin-up).
