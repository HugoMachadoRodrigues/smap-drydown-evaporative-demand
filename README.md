<div align="center">

# Cropland–grassland contrasts in SMAP soil-moisture drydowns

**What can the speed at which the soil surface dries, seen from space, tell about soil structure?**

[![Code: MIT](https://img.shields.io/badge/code-MIT-1f7fa8)](LICENSE)
[![Results: CC BY 4.0](https://img.shields.io/badge/results-CC%20BY%204.0-c8601e)](results/LICENSE.txt)
[![Python 3.12](https://img.shields.io/badge/python-3.12-55544f)](requirements.txt)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0002--8070--8126-a6ce39)](https://orcid.org/0000-0002-8070-8126)

[Results](#key-results) · [Figures](docs/FIGURES.md) · [Tables](docs/TABLES.md) · [Examples](#examples) · [Reproduce](docs/REPRODUCE.md) · [Data sources](docs/DATA_SOURCES.md) · [Data dictionary](docs/DATA_DICTIONARY.md) · [Cite](#how-to-cite)

</div>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/summary_dark.png">
  <img alt="Cropland to grassland ratio of the wet-stage loss rate by tercile of vapour pressure deficit for five SMAP sources. Every source is highest in the upper tercile; the DCA product is near 1 in the lower two." src="docs/img/summary_light.png">
</picture>

Code and author-generated results for:

> Rodrigues, H. *Cropland–grassland contrasts in satellite soil-moisture drydowns vary with evaporative demand and crop type and are not a direct measure of soil structure.* Manuscript in preparation for *Geoderma*.

## The question in one minute

Satellites see how fast the top few centimetres of soil dry after rain, and that speed is increasingly read as a sign of soil structure and health. Cultivation, however, changes two things at once: the **structure** of the surface horizon (compaction should slow drying) and the **cover** over it (bare soil dries faster). This repository measures both sides:

1. **What structure alone should do.** Pedons from the Kellogg Soil Survey Laboratory and SCAN stations give a benchmark: cropland about 5% *slower*.
2. **What SMAP sees.** 12,179 cropland and grassland cells (9 km) compared inside 187 one-degree blocks, mostly in the US Great Plains.
3. **What could explain the difference.** Evaporative demand, crop type and season, MODIS surface temperature, and 6,600 HYDRUS-1D runs.

## Key results

| Wet-stage loss rate, cropland ÷ grassland | Low VPD | Middle | High VPD |
|---|:---:|:---:|:---:|
| SMAP baseline product (DCA) | 0.98 (0.91–1.04) | 1.00 (0.96–1.06) | **1.20 (1.08–1.28)** |
| Single channel, H | **1.13 (1.03–1.23)** | 1.04 (0.96–1.12) | **1.20 (1.11–1.29)** |
| Single channel, V | **1.11 (1.03–1.18)** | 1.03 (0.98–1.10) | **1.18 (1.11–1.25)** |
| Brightness temperature, V | **1.08 (1.00–1.15)** | 1.03 (0.98–1.09) | **1.29 (1.13–1.39)** |
| Brightness temperature, H | **1.07 (1.00–1.14)** | 1.04 (0.99–1.11) | **1.33 (1.15–1.44)** |
| *Structural benchmark (compaction alone)* | | *0.95 (0.90–1.00)* | |

95% intervals; bold: the interval excludes 1. VPD: terciles of mean annual maximum vapour pressure deficit (< 14.6, 14.6–19.6, > 19.6 hPa). Full table with LST and regions: [Table 3](docs/TABLES.md#table-3).

- **The average hides a gradient.** The sample-wide DCA ratio is 1.075 (1.011–1.135), but in the lower two VPD terciles it is compatible with the structural benchmark.
- **Crop type and season matter.** Winter grains are fastest in autumn (1.39, 1.18–1.57); summer row crops are slowest in summer (0.87, 0.79–0.97). [Table 4](docs/TABLES.md#table-4)
- **The surface temperature agrees in sign.** After rain, cropland re-warms faster, by +0.05, +0.13 and +0.33 K d⁻¹ from low to high VPD.
- **In HYDRUS-1D, exposure outweighs compaction** in the top 5 cm, and residue damps the exposure effect. [Table 6](docs/TABLES.md#table-6)

<details>
<summary><b>What these results do not show</b></summary>

- The average is sensitive: it falls to 1.02 in cells with at least 60 wet-stage pairs and to 1.04 (0.99–1.08) outside 30–36° N, 100–104° W.
- With rain confirmed by Daymet it is 1.04 (0.98–1.11) with at least 8 pairs per cell and 1.005 (0.95–1.06) with at least 15; both intervals include 1.
- The sources disagree in the low-VPD tercile, and VPD, shrubland and region vary together.
- Fallow land is slower than grassland in autumn (0.67), which does not fit a simple exposure reading.
- Cover is inferred from crop calendars; no field records of residue or harvest were available.

</details>

## Selected figures

| | |
|:---:|:---:|
| [<img src="figures/fig1_design.png" alt="Study design: map of cells, one block, one drydown">](docs/FIGURES.md#figure-1) <br> **Fig. 1** Where and how the comparison is made | [<img src="figures/fig5_demand.png" alt="Contrast by VPD tercile, LST re-warming and number of pairs">](docs/FIGURES.md#figure-5) <br> **Fig. 5** Dependence on evaporative demand |
| [<img src="figures/fig4_crop_calendar.png" alt="Ratios by crop type and month">](docs/FIGURES.md#figure-4) <br> **Fig. 4** Crop type, season and climate | [<img src="figures/fig7_hydrus.png" alt="HYDRUS-1D water balance and scenario ratios">](docs/FIGURES.md#figure-7) <br> **Fig. 7** HYDRUS-1D: exposure against compaction |

All seven figures with captions: [docs/FIGURES.md](docs/FIGURES.md).

## Examples

```bash
git clone https://github.com/HugoMachadoRodrigues/smap-drydown-evaporative-demand.git
cd smap-drydown-evaporative-demand
pip install numpy pandas scipy matplotlib
```

**1. Read the published estimates** ([`examples/01_read_results.py`](examples/01_read_results.py))

```python
import pandas as pd
mod = pd.read_csv("results/modification.csv")
v = mod[mod.section == "V"].set_index("quantity")
print(v.loc["DCA main, VPD high", ["est", "ci_lo", "ci_hi"]])   # 1.20 (1.08-1.28)
```

**2. The loss rate of one drydown** ([`examples/02_loss_rate.py`](examples/02_loss_rate.py))

```python
k = (theta_a - theta_b) / dt / ((theta_a + theta_b) / 2 - theta_w)   # per day, per unit of water above the dry floor
```

**3. The within-block estimator on synthetic cells with a known effect** ([`examples/03_within_block_estimator.py`](examples/03_within_block_estimator.py))

```text
$ python examples/03_within_block_estimator.py
true ratio 1.080; estimated 1.069 (95% interval 1.031-1.107); 3,600 cells, 60 one-degree blocks, 15 bootstrap blocks
```

**4. Redraw Figs. 2–7 from the published results** (a few minutes, no downloads; needs `pip install -r requirements.txt`)

```bash
cp results/* data/processed/
python analysis/43_figures_revision.py
```

## How it works

```mermaid
flowchart LR
  A[SMAP 9 km<br>soil moisture] --> B[Drydowns<br>loss rate k]
  C[CDL crop and<br>grass shares] --> D[Within-block<br>contrast]
  B --> D
  E[Soil, climate,<br>terrain] --> D
  F[KSSL pedons +<br>SCAN stations] --> G[Structural<br>benchmark]
  D --> H[Contrast against<br>benchmark]
  G --> H
  D --> I[VPD, region,<br>crop type, season]
  J[MODIS LST,<br>Daymet rain] --> I
  K[HYDRUS-1D<br>6,600 runs] --> L[Exposure vs<br>compaction]
  I --> M[Interpretation]
  H --> M
  L --> M
```

Model: `ln k = b·T + covariates + 1° block effect`, with `T = f_crop − f_grass` (shares of the whole cell), so `exp(2b)` is the all-cropland ÷ all-grassland ratio. Intervals: bootstrap over 2° blocks (2,000 draws). Code: [`analysis/fe_common.py`](analysis/fe_common.py).

## Repository map

| Folder | Contents |
|---|---|
| [`analysis/`](analysis) | Numbered scripts, one line each in [docs/SCRIPTS.md](docs/SCRIPTS.md) |
| [`results/`](results) | Author-generated estimates and HYDRUS-1D output, described in [docs/DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md) |
| [`figures/`](figures) | Figures 1–7, PNG and PDF |
| [`docs/`](docs) | [Figures](docs/FIGURES.md), [tables](docs/TABLES.md), [scripts](docs/SCRIPTS.md), [data sources](docs/DATA_SOURCES.md), [dictionary](docs/DATA_DICTIONARY.md), [how to reproduce](docs/REPRODUCE.md) |
| [`examples/`](examples) | Short runnable examples |
| [`tools/`](tools) | Rebuilds the documentation (`python tools/make_docs.py`) |
| [`data/processed/`](data/processed) | Empty; the scripts write here |

**No third-party data are included.** Every input is public and downloaded by the scripts from its provider: see [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md).

## How to cite

Use GitHub's *Cite this repository* button ([`CITATION.cff`](CITATION.cff)). The Zenodo DOI of the release will be given here.

## Licence and contact

Code: [MIT](LICENSE). Results and figures: [CC BY 4.0](results/LICENSE.txt). Input data remain under their providers' terms.
Generative AI (Claude, Anthropic) assisted with writing, debugging and auditing the code and with the figures; the author is responsible for the content.

Hugo Rodrigues, University of Florida, IFAS Range Cattle Research and Education Center · [ORCID](https://orcid.org/0000-0002-8070-8126) · questions: [open an issue](https://github.com/HugoMachadoRodrigues/smap-drydown-evaporative-demand/issues)
