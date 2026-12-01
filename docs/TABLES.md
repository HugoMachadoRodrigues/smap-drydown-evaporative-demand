# Tables

All values are ratios (or differences, where stated) with 95% intervals from the bootstrap over 2° blocks. Tables 2–5 are generated from [`results/`](../results); rebuild with `python tools/make_docs.py`.

[1](#table-1) · [2](#table-2) · [3](#table-3) · [4](#table-4) · [5](#table-5) · [6](#table-6)

## Table 1

**Table 1.** HYDRUS-1D scenarios. Multipliers apply to the native van Genuchten parameters; ranges were sampled
uniformly (θs, n, LAI, m) or log-uniformly (α, Ks) in each draw, with the central case at their mid-points. Ranges for
tilled and reconsolidated layers follow Strudley et al. (2008), Schwen et al. (2011) and Alletto et al. (2015).

| Season | Scenario | 0–20 cm layer (θs, α, Ks multipliers) | Cover |
|---|---|---|---|
| Spring | Grassland (reference) | native | LAI 1–2.5, litter m 0.4–0.8, roots to 60 cm |
| Spring | Strictly bare | native | LAI 0, no transpiration, m = 1 |
| Spring | Sparse cover | native | LAI 0–0.5, roots to 20 cm |
| Spring | Compacted Ap under grass | 0.88–0.96, 0.5–1, 0.2–0.8; pan | as grassland |
| Spring | Loosened (freshly tilled) Ap under grass | 1.05–1.20, 1.5–4, 1.5–10 (n 0.9–1.0); pan | as grassland |
| Spring | Compacted Ap, bare | as compacted Ap | as strictly bare |
| Spring | Tilled Ap, bare | as loosened Ap | as strictly bare |
| Spring | No-till with residue | 0.95–1.00, 1, 0.5–1.0 | LAI 0–0.5, residue m 0.4–0.8 |
| Summer | Grassland (reference) | native | LAI 2–3.5, litter, roots to 60 cm |
| Summer | Row crop, closed canopy | reconsolidated 1.00–1.08, 1–2, 1–3; pan | LAI 3–5, roots to 100 cm |
| Autumn | Grassland (reference) | native | LAI 1–2.5, litter |
| Autumn | Stubble after winter-grain harvest | reconsolidated; pan | LAI 0, standing stubble m 0.5–0.9 |
| Autumn | Stubble after a tillage pass | loosened; pan | LAI 0, m 0.85–1.0 |

## Table 2

**Table 2.** Wet-stage loss-rate ratio, all-cropland / all-grassland cell of the same 1° block: sample-wide estimate and checks. DML: double machine learning. VOD: vegetation optical depth.

| Check | Variant | Ratio (95% CI) | Cells |
|---|---|---|---|
| Sample-wide estimate | k_wet, March–November | 1.075 (1.011–1.135) | 12,179 |
| Bootstrap block | 1° | 1.075 (1.030–1.121) | 12,179 |
|  | 4° | 1.075 (1.007–1.151) | 12,179 |
| Denominator of the shares | Conditional (classified pixels), 80% filter on them | 1.066 (1.007–1.124) | 15,119 |
|  | Conditional shares, whole-cell sample | 1.073 (1.010–1.132) | 12,179 |
| Rate definition | Log rate k_log | 1.077 (1.011–1.138) | 12,179 |
|  | Unscaled loss, same pairs | 1.073 (1.013–1.129) | 12,179 |
|  | Non-positive pairs kept | 1.076 (1.004–1.144) | 12,179 |
|  | Pairs with Δt ≤ 2 d (≥ 10 pairs) | 1.064 (1.003–1.125) | 11,735 |
|  | Pairs with Δt = 1 d (≥ 8 pairs) | 1.007 (0.961–1.054) | 10,060 |
| Rain screen, Apr–Oct 2015–2020, ≥ 8 pairs | No screen | 1.071 (0.995–1.146) | 11,921 |
|  | Confirmed wetting, < 1 mm between t0 and tb | 1.043 (0.980–1.107) | 11,222 |
|  | Confirmed wetting, no rain from ta to tb | 1.063 (0.996–1.127) | 10,264 |
|  | Confirmed wetting, no rain from t0 to tb | 1.040 (0.962–1.119) | 7,170 |
| Rain screen, Apr–Oct 2015–2020, ≥ 15 pairs | No screen | 1.060 (0.993–1.126) | 10,909 |
|  | Confirmed wetting, < 1 mm between t0 and tb | 1.005 (0.954–1.060) | 8,346 |
|  | Confirmed wetting, no rain from ta to tb | 1.024 (0.960–1.098) | 6,028 |
|  | Confirmed wetting, no rain from t0 to tb | 0.974 (0.887–1.099) | 1,771 |
| Period, ≥ 10 pairs | 2015–2021 | 1.075 (1.004–1.146) | 12,049 |
|  | 2022–2026 | 1.041 (0.991–1.093) | 10,966 |
|  | 2015–2021, cells in both | 1.030 (0.985–1.075) | 10,871 |
|  | 2022–2026, cells in both | 1.036 (0.987–1.087) | 10,871 |
| Period, ≥ 15 pairs | 2015–2021 | 1.077 (1.006–1.147) | 11,669 |
|  | 2022–2026 | 1.025 (0.979–1.074) | 10,090 |
|  | 2015–2021, cells in both | 1.020 (0.976–1.062) | 9,960 |
|  | 2022–2026, cells in both | 1.020 (0.973–1.067) | 9,960 |
| Minimum pairs per cell | 20 | 1.073 (1.013–1.131) | 11,901 |
|  | 30 | 1.058 (1.005–1.113) | 11,279 |
|  | 40 | 1.040 (0.997–1.086) | 10,478 |
|  | 60 | 1.018 (0.976–1.062) | 8,373 |
|  | 80 | 1.005 (0.967–1.050) | 5,936 |
| Radiometric support | T smoothed to 33 km | 1.184 (1.023–1.335) | 12,179 |
|  | T smoothed to 40 km | 1.208 (1.025–1.378) | 12,179 |
|  | 33 km, zero-cover cells as missing | 1.184 (1.023–1.335) | 12,179 |
|  | 40 km, zero-cover cells as missing | 1.207 (1.024–1.378) | 12,179 |
|  | Cell T, jointly with 33 km T | 1.009 (0.979–1.042) | 12,179 |
|  | 33 km T, jointly with cell T | 1.152 (0.959–1.337) | 12,179 |
|  | Homogeneous neighbourhoods | 1.119 (1.014–1.223) | 8,354 |
|  | Thinned to 18 km spacing | 1.071 (0.995–1.145) | 3,043 |
|  | Thinned to 27 km spacing | 1.064 (0.994–1.137) | 1,351 |
|  | Thinned to 36 km spacing | 1.073 (0.980–1.184) | 769 |
| Comparator | Cropland vs grassland/pasture only | 1.072 (1.016–1.127) | 12,179 |
|  | Shrubland vs grassland/pasture | 0.990 (0.909–1.081) | 12,179 |
|  | Cells with < 5% hay + shrubland | 1.031 (0.986–1.088) | 6,684 |
| Confounders | With seasonal VOD | 1.081 (1.020–1.140) | 12,179 |
|  | With slope and relief | 1.090 (1.019–1.154) | 12,179 |
|  | West of 97° W | 1.081 (1.015–1.146) | 11,367 |
|  | East of 97° W | 0.949 (0.866–1.178) | 812 |
| Analysis choices | Wet band > 0.6 | 1.064 (1.003–1.124) | 12,179 |
|  | Wet band > 0.8 | 1.079 (1.011–1.148) | 11,742 |
|  | Fixed-effect blocks 0.5° | 1.034 (0.992–1.074) | 12,179 |
|  | Fixed-effect blocks 2° (4° bootstrap) | 1.112 (1.024–1.193) | 12,179 |
|  | Cells ≥ 90% stable cropland + grassland | 1.088 (1.016–1.160) | 7,078 |
| Retrieval (same rules, Apr–Oct) | DCA product | 1.084 (1.023–1.142) | 12,057 |
|  | SCA-H | 1.144 (1.076–1.216) | 12,046 |
|  | SCA-V | 1.132 (1.073–1.191) | 12,163 |
|  | Brightness temperature V | 1.139 (1.066–1.210) | 11,397 |
|  | Brightness temperature H | 1.151 (1.073–1.228) | 11,567 |
| DML | soil and climate | 1.069 (1.025–1.122) | 12,179 |
|  | + terrain | 1.062 (1.002–1.116) | 12,179 |
|  | + county tillage shares | 1.072 (1.010–1.131) | 12,179 |

## Table 3

**Table 3.** Contrast by tercile of mean annual maximum vapour pressure deficit (VPD): ratio of the loss rate, and excess LST re-warming (K d⁻¹, after rain minus dry-spell placebo). The sample size differs by source.

| Source | Low VPD (< 14.6 hPa) | Middle (14.6–19.6 hPa) | High (> 19.6 hPa) | High, without 30–36° N, 100–104° W | All VPD, without it |
|---|---|---|---|---|---|
| DCA, March–November | 0.980 (0.913–1.043) | 1.003 (0.959–1.060) | 1.205 (1.082–1.281) | 1.144 (1.065–1.191) | 1.039 (0.991–1.082) |
| DCA, April–October rules | 0.985 (0.921–1.047) | 1.015 (0.967–1.082) | 1.205 (1.102–1.267) | 1.156 (1.083–1.194) | 1.053 (1.004–1.101) |
| SCA-H | 1.134 (1.026–1.227) | 1.037 (0.963–1.122) | 1.197 (1.106–1.287) | 1.116 (1.052–1.179) | 1.115 (1.052–1.181) |
| SCA-V | 1.112 (1.031–1.183) | 1.034 (0.978–1.104) | 1.179 (1.106–1.246) | 1.115 (1.060–1.152) | 1.109 (1.054–1.168) |
| Brightness temperature V | 1.081 (1.002–1.147) | 1.031 (0.977–1.093) | 1.287 (1.126–1.391) | 1.212 (1.022–1.352) | 1.100 (1.031–1.173) |
| Brightness temperature H | 1.073 (1.003–1.137) | 1.043 (0.989–1.110) | 1.331 (1.152–1.438) | 1.274 (1.078–1.412) | 1.109 (1.042–1.184) |
| DCA, share at 33 km | 0.980 (0.831–1.155) | 1.021 (0.917–1.170) | 1.466 (1.137–1.717) | 1.348 (1.142–1.530) | 1.104 (0.990–1.216) |
| Dry stage (DCA) | 0.964 (0.938–0.998) | 0.964 (0.932–0.994) | 0.925 (0.831–1.032) | 0.984 (0.840–1.128) | 0.971 (0.927–1.019) |
| LST excess, all seasons | +0.05 (0.01–0.10) | +0.13 (0.04–0.21) | +0.33 (0.21–0.44) | +0.26 (0.15–0.39) | +0.15 (0.09–0.20) |
| LST excess, spring | +0.29 (0.10–0.48) | +0.36 (0.08–0.61) | +0.57 (0.41–0.72) | +0.58 (0.37–0.80) | +0.42 (0.27–0.54) |
| LST excess, summer | +0.03 (−0.04 to 0.11) | +0.11 (−0.01 to 0.20) | +0.25 (0.09–0.36) | +0.21 (−0.00 to 0.35) | +0.11 (0.04–0.18) |
| LST excess, autumn | +0.08 (−0.01 to 0.20) | +0.18 (0.05–0.33) | +0.25 (0.16–0.33) | +0.19 (0.10–0.30) | +0.15 (0.08–0.23) |

## Table 4

**Table 4.** Wet-stage ratio by crop type and season, against grassland/pasture in the same 1° block (exploratory; pointwise 95% intervals).

| Crop type | All months | March–May | June–August | September–November |
|---|---|---|---|---|
| Winter small grains | 1.198 (1.064–1.341) | 1.077 (0.942–1.235) | 1.142 (0.990–1.313) | 1.393 (1.181–1.569) |
| Summer row crops | 1.108 (0.991–1.213) | 1.086 (0.986–1.207) | 0.869 (0.789–0.972) | 1.058 (0.962–1.166) |
| Spring small grains | 1.055 (0.904–1.211) | 1.025 (0.853–1.202) | 1.131 (0.998–1.252) | 1.029 (0.891–1.212) |
| Fallow and idle | 0.842 (0.710–1.009) | 0.845 (0.681–1.052) | 1.077 (0.846–1.423) | 0.666 (0.564–0.841) |
| Alfalfa | 0.557 (0.409–0.793) | 0.541 (0.378–0.827) | 0.626 (0.474–0.977) | 0.566 (0.416–0.788) |

## Table 5

**Table 5.** MODIS land surface temperature after rain: crop − grass difference in the slope of relative LST over days 0–5 (K d⁻¹).

| Season | After rain | Dry-spell placebo | Excess (after rain − placebo) | Cells |
|---|---|---|---|---|
| April–May | +0.46 (0.34–0.57) | −0.00 (−0.07 to 0.06) | +0.46 (0.33–0.57) | 3,662 |
| June–August | +0.09 (0.02–0.16) | −0.05 (−0.08 to −0.02) | +0.14 (0.07–0.21) | 10,589 |
| September–October | +0.22 (0.14–0.30) | +0.05 (0.03–0.07) | +0.17 (0.09–0.24) | 6,706 |
| All | +0.20 (0.13–0.28) | +0.02 (0.01–0.03) | +0.18 (0.11–0.26) | 10,869 |

## Table 6

**Table 6.** HYDRUS-1D: wet-stage k of the 0–5 cm layer and water lost from 0–5 cm on day 0–1, ratio to grassland of
the same draw, soil and season. Post-change k: median over the post-event daily pairs with relative wetness above 0.7,
with θw and θ95 from the run's pre-event series. Season-long k: all wet-stage pairs of the run, spin-up and event, with
θw and θ95 from the whole series (realistic history only). Ranges are the medians over the random draws (96–99 valid ratios per soil; the central case is excluded) for the three soils
(silt loam, loam, sandy loam); for the controlled post-change k, the lowest 5th and the highest 95th percentile across
the soils are also given.

| Scenario (spring unless stated) | Post-change k, controlled | 5th–95th pct | Post-change k, realistic | Season-long k, realistic | Day 0–1 loss, controlled / realistic |
|---|---|---|---|---|---|
| Compacted Ap under grass | 0.96–0.98 | 0.54–1.02 | same | 0.98–0.99 | 0.92–1.00 |
| Loosened Ap under grass | 0.99–1.06 | 0.67–1.25 | same | 0.98–1.01 | 1.01–1.04 |
| Strictly bare | 1.35–1.44 | 1.06–1.69 | 1.13–1.60 | 1.56–1.63 | 1.28–1.33 / 1.07–1.21 |
| Compacted Ap, bare | 1.28–1.34 | 0.79–1.60 | 1.09–1.12 | 1.19–1.49 | 1.21–1.33 / 0.93–0.96 |
| Tilled Ap, bare | 1.34–1.57 | 0.78–2.00 | 1.22–1.99 | 1.58–1.74 | 1.35–1.38 / 1.16–1.29 |
| No-till with residue | 1.02–1.05 | 0.77–1.33 | 0.86–1.17 | 1.09–1.16 | 1.03–1.09 / 0.86–1.02 |
| Autumn stubble after harvest | 1.04–1.16 | 0.71–1.42 | 0.84–1.26 | 1.21–1.24 | 1.04–1.08 / 0.83–0.96 |
| Autumn stubble, tilled | 1.34–1.50 | 0.25–2.00 | 1.20–1.92 | 1.46–1.67 | 1.33–1.34 / 1.08–1.29 |
| Summer row crop, closed canopy | — | — | 1.09–1.11 | 1.08–1.12 | — / 1.02–1.07 |
