# Figures

The seven figures of the manuscript. Vector versions (PDF) are in [`figures/`](../figures). Section numbers refer to the manuscript.

## Figure 1

![Figure 1](../figures/fig1_design.png)

**Fig. 1.** Study design. (a) The 12,179 SMAP 9 km cells of the analysis (187 one-degree blocks; selection in Section 3.3), coloured by T, the share of the whole cell under stable cropland minus stable grassland (CDL 2015–2021). Triangles mark the NEON eddy-covariance towers. (b) One block (41–42° N, 102–103° W; 93 cells) on the native EASE2 grid; each cell is compared only with the cells of its own block, with soil and climate covariates. (c) Measurement of the loss rate on a real drydown of the outlined cropland cell (first morning overpass after rain: 5 May 2020). For each pair of consecutive overpasses, k = [(θa − θb)/Δt]/(θ̄ − θw), with θw the cell's dry floor; only pairs with relative moisture above 0.7 (shaded band) enter the wet-stage value (Section 3.1).

[PDF](../figures/fig1_design.pdf) · script [`42_figures.py`](../analysis/42_figures.py) (`python analysis/42_figures.py 1`)

## Figure 2

![Figure 2](../figures/fig2_main_result.png)

**Fig. 2.** Sample-wide contrast and the structural benchmark. (a) Ratio of k between an all-cropland and an all-grassland cell of the same 1° block, exp(2b), for the wet stage (all months and by season) and the dry stage (relative moisture 0.2–0.5) (Section 3.3). Bars: 95% intervals from a bootstrap over 2° blocks; filled markers: interval excludes 1. Dashed line and grey band: structural benchmark from pedons and stations, 0.95 (0.903–1.002) (Section 3.2). (b) Ratio in 1,000 maps with T permuted within blocks; the vertical line marks the observed ratio. (c) k by cropland-share bin relative to cells with less than 20% cropland; band: 95% interval.

[PDF](../figures/fig2_main_result.pdf) · script [`43_figures_revision.py`](../analysis/43_figures_revision.py) (`python analysis/43_figures_revision.py 2`)

## Figure 3

![Figure 3](../figures/fig3_checks.png)

**Fig. 3.** Checks on the sample-wide wet-stage contrast (Section 3.4). Each row is the ratio of k, all-cropland / all-grassland cell, with its 95% interval (model and bootstrap of Fig. 2a; filled marker: interval excludes 1), grouped by rate definition, rain screen (2015–2020; t0 wetting observation, ta and tb the overpasses of the pair), period, soil-moisture source (DCA, SCA-H, SCA-V retrievals and brightness temperatures), grassland comparator, support at which T is measured (Gaussian kernels of 33 and 40 km FWHM, an approximation to the sensor's weighting) and analysis choices.

[PDF](../figures/fig3_checks.pdf) · script [`43_figures_revision.py`](../analysis/43_figures_revision.py) (`python analysis/43_figures_revision.py 3`)

## Figure 4

![Figure 4](../figures/fig4_crop_calendar.png)

**Fig. 4.** Crop type, season and climate (Section 3.5). (a) Ratio of k between a cell entirely under one crop type and a cell entirely under grassland/pasture in the same block, by month of the wetting. Asterisks (bold): pointwise 95% interval excludes 1; solid boxes: the simultaneous band over the 35 crop × month estimates excludes 1; dashed boxes: months of bare soil or stubble in the Great Plains calendar. The analysis is exploratory, and alfalfa never covers more than 45% of a cell. (b) Ratio within terciles of maximum VPD and mean temperature, across the sample (orange) and within regions (grey); 95% intervals.

[PDF](../figures/fig4_crop_calendar.pdf) · script [`43_figures_revision.py`](../analysis/43_figures_revision.py) (`python analysis/43_figures_revision.py 4`)

## Figure 5

![Figure 5](../figures/fig5_demand.png)

**Fig. 5.** Dependence on evaporative demand (Section 4.4). (a) Ratio of wet-stage k, all-cropland / all-grassland, by tercile of mean annual maximum VPD for the DCA product, the single-channel retrievals and the brightness temperatures; H*: upper tercile without 30–36° N, 100–104° W. Grey band: structural benchmark. (b) Excess LST re-warming after rain in the same terciles. (c) DCA ratio by minimum number of wet-stage pairs per cell (filled: interval excludes 1) and outside and inside the box. 95% intervals from the bootstrap over 2° blocks; the box and the groups by number of pairs are exploratory.

[PDF](../figures/fig5_demand.pdf) · script [`43_figures_revision.py`](../analysis/43_figures_revision.py) (`python analysis/43_figures_revision.py 5`)

## Figure 6

![Figure 6](../figures/fig6_thermal.png)

**Fig. 6.** Complementary thermal evidence from MODIS Aqua daytime land surface temperature (Section 3.6). Curves show the change in relative LST since day 0, cropland cell minus grassland cell, after rain-confirmed wettings (solid) and in dry-spell windows (dashed), for the balanced cohort of windows with valid LST on days 0–2; shading: 95% intervals. Text boxes: the excess re-warming over days 0–5 (Table 5) and the size of the balanced cohort. (a) April–May, (b) June–August, (c) September–October; 2015–2020.

[PDF](../figures/fig6_thermal.pdf) · script [`43_figures_revision.py`](../analysis/43_figures_revision.py) (`python analysis/43_figures_revision.py 6`)

## Figure 7

![Figure 7](../figures/fig7_hydrus.png)

**Fig. 7.** HYDRUS-1D: compaction slows the wet-stage loss of the top 5 cm slightly, and exposure speeds it up (scenarios in Table 1; Section 3.7). (a) Water balance of the 0–5 cm layer over days 0–3 after 25 mm of spring rain, silt loam, means over the 99 random parameter draws: evaporation, root uptake and drainage through 5 cm (losses, above zero), upward supply from below (hatched, below zero) and the net loss (black line), with grass history (controlled) and own history (realistic) before the event. (b) Post-change wet-stage k of the 0–5 cm layer, ratio to the grassland run of the same draw, soil and season, over the 99 random draws and three soils (a few ratios undefined; Section 3.7). Grey: controlled history; orange: realistic history. Boxes: 25th–75th percentiles; lines: 5th–95th; white ticks: medians. Grey band: structural benchmark; orange band: SMAP (DCA) contrast across VPD terciles. 6,600 runs; mass-balance error at most 0.94%.

[PDF](../figures/fig7_hydrus.pdf) · script [`43_figures_revision.py`](../analysis/43_figures_revision.py) (`python analysis/43_figures_revision.py 7`)
