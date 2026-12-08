# European Heat Summers 1807 and 1811 in ModE-RA

Case study for the course **Climatology III** (University of Bern, HS 2026).

**Authors:** Antonia Schibbe, Shona Rae, Federica Bruno

---

## Overview

This repository contains the R script and figures used for our poster on the European heat summers of **1807** and **1811**. Using the monthly paleo-reanalysis **ModE-RA**, we investigate:

1. **How exceptional** were the summers of 1807 and 1811 across Europe?
2. **Which atmospheric circulation** (highs, lows, blocking) was associated with them?
3. Was the heat preceded by a **dry spring**?
4. How does the organisation of the circulation in **summer** differ from **winter**?

Note: ModE-RA is monthly, so the analysis shows **hot summers and months**, not individual heatwave episodes lasting a few days.

---

## Repository structure

```
.
├── README.md                     # this file
├── heatwaves_poster_english.R    # full analysis script (reading, statistics, figures)
├── figures/                      # PNG figures produced by the script
└── european heatwaves/           # ModE-RA input data (NOT included, see below)
```

---

## Data

We use the **ModE-RA ensemble mean** (Valler et al., 2024), a global monthly paleo-reanalysis covering 1421–2008. The following files are required and must be placed in the folder `european heatwaves/`:

| Variable | File |
|---|---|
| 2 m temperature | `ModE-RA_ensmean_temp2_abs_1420-2009nc.sec` |
| Geopotential height 500 hPa | `ModE-RA_ensmean_geopoth_50000_abs_1420-2009.nc` |
| Sea-level pressure | `ModE-RA_ensmean_slp_abs_1420-2009nc.sec` |
| Total precipitation | `ModE-RA_ensmean_totprec_abs_1420-2009nc.sec` |

The data files are **not included** in this repository because of their size. They were provided in the course and are available from the ModE-RA project (https://mode-ra.unibe.ch).

---

## Requirements

- **R** (version 4.x)
- R packages: `ncdf4`, `maps`

```r
install.packages(c("ncdf4", "maps"))
```

---

## How to run

1. Place the four ModE-RA files in the folder `european heatwaves/`.
2. Open `heatwaves_poster_english.R` and adjust the working directory in section 0:
   ```r
   setwd("path/to/this/repository")
   ```
3. Run the whole script. The figures are saved as PNG files in the working directory, and the key numbers for the poster are printed to the console.

Reading the global files needs a few GB of memory and can take a few minutes.

---

## Script structure

| Section | Content |
|---|---|
| 0 | Packages, file paths, **parameters** (target years, periods, seasons, domains) |
| 1 | Functions: reading ModE-RA, seasonal means, anomalies, z-values, European index, regression, plotting |
| 2 | Reading the data, unit conversion, land mask, plausibility checks |
| 3 | **Main analysis** (summer JJA, spring MAM): figures 1–3 |
| 4 | **Sensitivity check** (summer JA, spring AM): same figures + comparison table |
| 5 | **PCA** of SLP north of 20° N, winter (DJF) vs. summer (JJA): figures 4–6 |

All important settings are defined at the top of the script and can be changed there.

---

## Methods

| Setting | Choice | Reason |
|---|---|---|
| Target years | 1807, 1811 | — |
| Seasons | Summer JJA, spring MAM (check: JA, AM) | JA covers the hot phases of 1807 (Stucki et al., 2026) |
| Reference period (anomalies) | 1806–1835, without 1807 and 1811 | as in Stucki et al. (2026) |
| Analysis period (regression, PCA) | 1781–1850 | pre-industrial; denser pressure observations from 1781 |
| European index | Area-weighted mean over European **land**, 10° W–40° E, 35–72° N | land only, weighted by cos(latitude) |
| Map domain | 30° W–45° E, 30–72° N | includes the North Atlantic to show the full circulation pattern |

**Statistical methods** (following the course exercises):

- **Anomalies and composites:** deviation of 1807 and 1811 from the reference mean; temperature as **z-values** (anomaly / standard deviation), precipitation in % of the mean.
- **Regression:** at every grid point, Z500 is regressed on the standardised European temperature index (`lm`, 1781–1850 without the target years). The result shows the typical circulation of hot summers (m per 1 SD). Dots mark p < 0.05.
- **Pattern correlation:** spatial correlation between the regression map and the observed Z500 anomalies of 1807 and 1811.
- **PCA / EOF:** SLP north of 20° N, standardised and weighted by √cos(latitude), computed with `prcomp` as in the course script; winter and summer compared.
- **Ranking:** rank of 1807 and 1811 among all summers 1750–2000 (European index).

---

## Output

| File | Content |
|---|---|
| `fig1_T_Z500_JJA.png` | Summer temperature (z-value) and Z500 anomaly, 1807 and 1811 |
| `fig2_Prec_SLP_MAM.png` | Spring precipitation (% of mean) and SLP anomaly |
| `fig3_Regression_Z500_JJA.png` | Regression of Z500 on the European temperature index (typical hot summer) |
| `fig1/2/3_..._JA / _AM.png` | Same figures for the sensitivity check (July–August, April–May) |
| `fig4_EOF_SLP_Winter_Summer.png` | First two EOF patterns of SLP, winter and summer |
| `fig5_PC_TimeSeries_Winter_Summer.png` | Corresponding PC time series, 1807 and 1811 marked |
| `fig6_EOF_Variance_Winter_Summer.png` | Explained variance of PC1–5, winter vs. summer |

---

## Main findings

- 1807 was among the **warmest summers** of the period (rank 10 of 101 in 1750–1850; rank 3 for July–August). 1811 was clearly warm as well (rank 22).
- In both summers an **upper-level high (ridge/blocking)** lay over the warm core, with a **trough over the North Atlantic** to the northwest. In 1807 the core was over Central Europe, in 1811 further east (Poland, Baltic).
- The Z500 anomalies of both summers closely resemble the **typical hot-summer pattern** derived from the regression.
- There was **no large-scale dry spring**. The heat was driven by the summer circulation, and summer precipitation was reduced mainly beneath the high.
- In winter, SLP variability is dominated by one clear mode (AO/NAO). In summer, the leading modes are weak and not well separated: summer heat is produced by **regional** circulation patterns.

---

## Limitations

- **Monthly data:** individual heatwave episodes cannot be resolved.
- **Ensemble mean:** averaging over 20 members damps extremes, so the true anomalies were probably larger.
- **Reference period 1806–1835** falls largely in a volcanically cool phase (1809 eruption, Tambora 1815, Dalton Minimum). Anomalies may therefore be somewhat overestimated. Ranks and regression do not depend on this choice.
- **Z500:** no upper-air observations were assimilated in ModE-RA, so Z500 is derived from surface observations via model covariances. It also partly reflects the warming of the air column.
- **Precipitation:** reconstruction skill varies regionally and depends on where precipitation data were assimilated.
- **Statistics:** regression, correlation and PCA show associations, not causation. Two events are too few to test drivers statistically.
- **PCA:** may be affected by the changing observation network around 1781 and by the outlier year 1783 (Laki eruption).

---

## References

- Brönnimann, S. (2025). Lecture slides, Climatology III, Week 10: *The past 350 years*. University of Bern.
- Brönnimann, S., et al. (2019). Last phase of the Little Ice Age forced by volcanic eruptions. *Nature Geoscience*, 12, 650–656.
- Cassou, C., Terray, L., & Phillips, A. S. (2005). Tropical Atlantic influence on European heat waves. *Journal of Climate*, 18, 2805–2811.
- Stucki, P., et al. (2026). *Climate of the Past*, 22, 517–540.
- Valler, V., Franke, J., Brugnara, Y., et al. (2024). ModE-RA: a global monthly paleo-reanalysis of the modern era 1421 to 2008. *Scientific Data*, 11, 36. https://doi.org/10.1038/s41597-023-02733-8
