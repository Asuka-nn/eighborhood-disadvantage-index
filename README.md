# Neighborhood Disadvantage Index and Health Outcomes

**Author:** Yuchen Ding  
**Language:** R  
**Key packages:** `tidycensus`, `tidyverse`, `ggplot2`, `modelsummary`

---

## Overview

This project constructs a **Neighborhood Disadvantage Index** for all U.S. census tracts (~70,000) using American Community Survey (ACS) data, then examines its association with two health outcomes — poor mental health and obesity — from the CDC PLACES dataset.

The index is derived via Principal Component Analysis (PCA) on eight socioeconomic indicators. The first principal component explains ~58% of the variance and is interpreted as a composite measure of neighborhood-level disadvantage.

---

## Data Sources

| Dataset | Source | Access |
|---|---|---|
| ACS 5-year estimates (2015–2019) | U.S. Census Bureau | via `tidycensus` API |
| CDC PLACES 2021 (tract-level) | CDC / PLACES | [Download here](https://chronicdata.cdc.gov/500-Cities-Places/PLACES-Census-Tract-Data-GIS-Friendly-Format-2021-/yjkw-uj5s) |

A free Census API key is required. Register at: https://api.census.gov/data/key_signup.html

---

## Repository Structure

```
├── neighborhood_disadvantage_index.R   # Main analysis script (all 3 parts)
├── PLACES_CensusTract_2021.csv         # CDC PLACES data (not tracked; download separately)
├── outputs/
│   ├── regression_table.docx           # Publication-style regression table
│   ├── fig1_disadvantage_distribution.png
│   └── fig2_disadvantage_mental_health.png
└── README.md
```

> **Note:** Raw data files are not included in this repository. See the Data Sources section above for download links.

---

## Methods

**Part 1 — Data Acquisition**  
ACS 5-year estimates are pulled for all 50 states via the Census API (looping by state, as the API does not support a single national tract-level call). CDC PLACES crude prevalence estimates for mental health (`MHLTH`) and obesity (`OBESITY`) are loaded from a local CSV.

**Part 2 — Index Construction**  
Eight ACS-derived variables are used in PCA after log-transforming right-skewed variables (skewness > 2). Housing crowding (`pct_crowded`) is excluded from PCA due to near-zero correlations with all other indicators (r = 0.04–0.34), which suggests it captures immigrant concentration or urban density rather than economic disadvantage. PC1 is sign-reversed so that higher values indicate greater disadvantage.

| Variable | ACS Table | Transformation |
|---|---|---|
| % below poverty line | B17001 | none |
| % receiving SNAP | B22003 | none |
| % no high school diploma | B06009 | none |
| % renter-occupied | B25003 | none |
| % uninsured (under 65) | B27010 | none |
| Unemployment rate | B23025 | log |
| % female-headed HH w/ children | B11012 | log |
| Median household income | B19013 | log (sign-reversed in index) |

**Part 3 — Regression Analysis**  
OLS models regress each health outcome on the disadvantage index. Robustness checks include: (1) adding tract-level controls (log population, renter rate), and (2) replacing the PCA index with an equal-weight z-score composite.

---

## How to Reproduce

1. Clone this repository
2. Obtain a Census API key and replace `"YOUR_API_KEY"` in the script
3. Download CDC PLACES 2021 data and save as `PLACES_CensusTract_2021.csv` in the project root
4. Install required packages:
   ```r
   install.packages(c("tidycensus", "tidyverse", "janitor",
                      "moments", "modelsummary"))
   ```
5. Run `neighborhood_disadvantage_index.R` end-to-end

---

## Key Findings

- The disadvantage index is positively associated with both poor mental health prevalence and obesity prevalence across U.S. census tracts.
- Results are robust to the inclusion of tract-level controls and to the use of an equal-weight z-score index in place of PCA.
