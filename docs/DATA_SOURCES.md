# Data sources

[← README](../README.md) · [Reproduce](REPRODUCE.md)

No input data are redistributed. Each script downloads its own inputs from the provider. Please cite the providers.

| Data | Provider | DOI | Downloaded by |
|---|---|---|---|
| SMAP L3 enhanced 9 km soil moisture, SPL3SMP_E v006 (AM, PM, brightness temperatures, SCA retrievals) | [NASA NSIDC DAAC](https://nsidc.org/data/spl3smp_e/versions/6), through Earthdata OPeNDAP ([free login](https://urs.earthdata.nasa.gov/)) | [10.5067/M20OXIZHY3RJ](https://doi.org/10.5067/M20OXIZHY3RJ) | [`02b_smap_opendap.py`](../analysis/02b_smap_opendap.py) |
| Cropland Data Layer 2015–2021 | [USDA NASS](https://www.nass.usda.gov/Research_and_Science/Cropland/SARS1a.php), through [Planetary Computer](https://planetarycomputer.microsoft.com/dataset/usda-cdl) | — | [`01`](../analysis/01_greatplains_feasibility.py), [`20`](../analysis/20_crop_types.py), [`35`](../analysis/35_grass_subclasses.py), [`24`](../analysis/24_insitu_check.py) |
| Ecoregions of North America (Great Plains boundary) | [US EPA](https://www.epa.gov/eco-research/ecoregions-north-america) | — | [`01`](../analysis/01_greatplains_feasibility.py) |
| MIrAD-US 2017 irrigated agriculture, 250 m | [USGS ScienceBase](https://www.sciencebase.gov/catalog/item/5db08e84e4b0b0c58b56e04f) | [10.5066/P9NA3EO8](https://doi.org/10.5066/p9na3eo8) | [`07b_irrigation.py`](../analysis/07b_irrigation.py) |
| SoilGrids 2.0 sand and clay | [ISRIC](https://www.isric.org/explore/soilgrids) | [10.5194/soil-7-217-2021](https://doi.org/10.5194/soil-7-217-2021) | [`07_cell_covariates.py`](../analysis/07_cell_covariates.py) |
| PRISM annual precipitation, temperature and maximum VPD, 4 km | [PRISM Climate Group](https://prism.oregonstate.edu/) | — | [`07_cell_covariates.py`](../analysis/07_cell_covariates.py) |
| Copernicus DEM, 90 m | [Planetary Computer](https://planetarycomputer.microsoft.com/dataset/cop-dem-glo-90) | [10.5069/G9028PQB](https://doi.org/10.5069/g9028pqb) | [`19b_terrain.py`](../analysis/19b_terrain.py) |
| Census of Agriculture, county tillage practices | [USDA NASS](https://www.nass.usda.gov/AgCensus/) | — | [`22_tillage.py`](../analysis/22_tillage.py) |
| County boundaries 2022 | [US Census Bureau](https://www.census.gov/geographies/mapping-files/time-series/geo/cartographic-boundary.html) | — | [`22_tillage.py`](../analysis/22_tillage.py) |
| KSSL laboratory data | USDA NRCS, through [Soil Data Access](https://sdmdataaccess.sc.egov.usda.gov/) | — | [`10`](../analysis/10_station_pedons.py), [`14`](../analysis/14_kssl_ap_contrast.py), [`17`](../analysis/17_scan_national_anchor.py) |
| SCAN daily soil moisture | USDA NRCS, [AWDB REST API](https://wcc.sc.egov.usda.gov/awdbRestApi/swagger-ui/index.html) | — | [`03`](../analysis/03_stations_download.py), [`17`](../analysis/17_scan_national_anchor.py) |
| USCRN hourly soil moisture | [NOAA NCEI](https://www.ncei.noaa.gov/products/land-based-station/us-climate-reference-network) | — | [`03_stations_download.py`](../analysis/03_stations_download.py) |
| MODIS Aqua land surface temperature, MYD11A1 v061 | NASA LP DAAC, through [Planetary Computer](https://planetarycomputer.microsoft.com/dataset/modis-11A1-061) | [10.5067/MODIS/MYD11A1.061](https://doi.org/10.5067/modis/myd11a1.061) | [`30a_lst_extract.py`](../analysis/30a_lst_extract.py) |
| Daymet v4 daily precipitation | ORNL DAAC, through [Planetary Computer](https://planetarycomputer.microsoft.com/dataset/daymet-daily-na) | [10.3334/ORNLDAAC/2129](https://doi.org/10.3334/ornldaac/2129) | [`30c_daymet_rain.py`](../analysis/30c_daymet_rain.py) |
| NEON fluxes, soil water, precipitation, throughfall (RELEASE-2026) | [NEON](https://data.neonscience.org/) | [xymh-2v16](https://doi.org/10.48443/xymh-2v16), [h349-2y77](https://doi.org/10.48443/h349-2y77), [v29j-eg88](https://doi.org/10.48443/v29j-eg88), [43q7-9670](https://doi.org/10.48443/43q7-9670) | [`32a_neon_download.py`](../analysis/32a_neon_download.py) |
| HYDRUS-1D 4.08 Fortran source | [phydrus/source_code](https://github.com/phydrus/source_code) (LGPL-3.0), driven with [phydrus](https://github.com/phydrus/phydrus) | — | [`00_build_hydrus.py`](../analysis/00_build_hydrus.py) |
