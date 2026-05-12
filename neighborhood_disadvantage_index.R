# ============================================================
# Project : Neighborhood Disadvantage Index and Health Outcomes
# Date    : April 2026
# Author  : Yuchen Ding
#
# This file contains three parts:
#   Part 1 -- Data Acquisition: Pull ACS 5-year estimates for
#             all US census tracts (~73,000) via Census API,
#             merge with CDC PLACES health outcome data
#   Part 2 -- Data Cleaning & Index Construction: Compute
#             socioeconomic proportions, handle missingness,
#             apply log transforms, construct Neighborhood
#             Disadvantage Index via PCA
#   Part 3 -- Analysis: OLS regression of disadvantage index
#             on health outcomes; robustness checks with
#             z-score index and tract-level controls
#
# Data sources: ACS 5-year estimates 2015-2019 (via tidycensus API);
#               CDC PLACES 2021 release
# Output      : analysis_data.csv; regression tables (.docx);
#               scatter plots and histogram (PNG)
# ============================================================


# ============================================================
# PART 1: DATA ACQUISITION
# ============================================================

library(tidycensus)
library(tidyverse)
library(janitor)

# Set your Census API key (get one at https://api.census.gov/data/key_signup.html)
census_api_key("YOUR_API_KEY", install = TRUE, overwrite = TRUE)


# ---- 1.1 Define ACS variable codes ----

acs_vars <- c(
  # Poverty
  poverty_num        = "B17001_002",  # Below poverty line
  poverty_denom      = "B17001_001",  # Total with known poverty status
  # SNAP / food assistance
  snap_num           = "B22003_002",  # HHs receiving SNAP
  snap_denom         = "B22003_001",  # Total households
  # Income
  median_income      = "B19013_001",  # Median household income
  # Education (25+)
  no_hs_num          = "B06009_002",  # Less than high school diploma
  no_hs_denom        = "B06009_001",  # Total population 25+
  # Employment
  unemployed_num     = "B23025_005",  # Unemployed in labor force
  labor_force        = "B23025_003",  # Total civilian labor force
  # Female-headed households
  female_hh_num      = "B11012_010",  # Female HH, no spouse, with children
  hh_total           = "B11012_001",  # Total households
  # Housing tenure
  renter_num         = "B25003_003",  # Renter-occupied units
  housing_total      = "B25003_001",  # Total occupied units
  # Housing crowding (>1 person per room)
  crowded_num        = "B25014_005",  # 1.01-1.50 occupants per room
  crowded_denom      = "B25014_001"   # Total occupied units
)


# ---- 1.2 Pull ACS 5-year estimates at census tract level (all US) ----
# Census API does not support pulling all tracts in one call; loop by state

all_states <- fips_codes %>%
  distinct(state_code, state) %>%
  filter(as.numeric(state_code) <= 56)  # excludes territories

acs_raw <- map_dfr(
  all_states$state_code,
  function(s) {
    get_acs(
      geography = "tract",
      variables = acs_vars,
      year      = 2019,
      survey    = "acs5",
      state     = s,
      output    = "wide",
      geometry  = FALSE
    )
  }
)
# Retrieved ~73,000 census tracts


# ---- 1.3 Load CDC PLACES 2021 (tract-level health outcomes) ----
# Download from: https://chronicdata.cdc.gov/500-Cities-Places/PLACES-Census-Tract-Data-GIS-Friendly-Format-2021-/yjkw-uj5s

places_raw <- read_csv("PLACES_CensusTract_2021.csv")

places_clean <- places_raw %>%
  filter(MeasureId %in% c("MHLTH", "OBESITY"),  # mental health + obesity
         DataValueTypeID == "CrdPrv") %>%        # crude prevalence only
  select(LocationID, MeasureId, Data_Value, TotalPopulation) %>%
  pivot_wider(names_from = MeasureId, values_from = Data_Value) %>%
  rename(GEOID = LocationID, pct_mental = MHLTH, pct_obesity = OBESITY)


# ============================================================
# PART 2: DATA CLEANING & INDEX CONSTRUCTION
# ============================================================

# ---- 2.1 Compute proportions; keep estimate columns only ----

acs_clean <- acs_raw %>%
  select(GEOID, NAME, ends_with("E")) %>%  # drop margins of error
  mutate(
    pct_poverty    = poverty_numE   / poverty_denomE,
    pct_snap       = snap_numE      / snap_denomE,
    pct_no_hs      = no_hs_numE     / no_hs_denomE,
    pct_unemployed = unemployed_numE / labor_forceE,
    pct_female_hh  = female_hh_numE / hh_totalE,
    pct_renter     = renter_numE    / housing_totalE,
    pct_crowded    = crowded_numE   / crowded_denomE,
    median_income  = median_incomeE
  ) %>%
  select(GEOID, NAME, starts_with("pct_"), median_income)


# ---- 2.2 Fix uninsured variable (B18135 has sparse coverage) ----
# Use B27010 instead for better tract-level coverage

uninsured_fix <- map_dfr(
  all_states$state_code,
  function(s) {
    get_acs(
      geography = "tract",
      variables = c(uninsured_under65_num   = "B27010_033",
                    uninsured_under65_denom  = "B27010_001"),
      year      = 2019,
      survey    = "acs5",
      state     = s,
      output    = "wide",
      geometry  = FALSE
    )
  }
) %>%
  mutate(pct_uninsured = uninsured_under65_numE / uninsured_under65_denomE) %>%
  select(GEOID, pct_uninsured)

acs_clean <- acs_clean %>%
  left_join(uninsured_fix, by = "GEOID") %>%
  filter(complete.cases(.))

message("Final ACS tract count: ", nrow(acs_clean))


# ---- 2.3 Merge ACS and PLACES ----

analysis_data <- acs_clean %>%
  inner_join(places_clean, by = "GEOID")

message("Merged tracts: ", nrow(analysis_data))
message("Lost at merge: ", nrow(acs_clean) - nrow(analysis_data),
        " (PLACES omits low-population tracts)")


# ---- 2.4 Log-transform right-skewed variables (skewness > 2) ----

library(moments)

analysis_data <- analysis_data %>%
  mutate(
    log_pct_crowded    = log(pct_crowded    + 0.001),
    log_pct_unemployed = log(pct_unemployed + 0.001),
    log_pct_female_hh  = log(pct_female_hh  + 0.001),
    log_median_income  = log(median_income)
  )


# ---- 2.5 PCA: construct Neighborhood Disadvantage Index ----
# Note: log_pct_crowded excluded — near-zero correlations with all other vars
# (r = 0.04–0.34), suggesting it captures immigrant concentration / urban
# density rather than economic disadvantage per se.

pca_vars <- analysis_data %>%
  select(pct_poverty, pct_snap, pct_no_hs, pct_renter, pct_uninsured,
         log_pct_unemployed, log_pct_female_hh, log_median_income)

pca_result <- prcomp(pca_vars, scale. = TRUE, center = TRUE)

summary(pca_result)         # PC1 explains ~58% of variance
pca_result$rotation[, 1:3]  # inspect loadings

# Extract PC1; reverse sign so higher = more disadvantaged
analysis_data <- analysis_data %>%
  mutate(disadvantage_index = -pca_result$x[, 1])


# ============================================================
# PART 3: REGRESSION ANALYSIS
# ============================================================

library(modelsummary)

# ---- 3.1 Main OLS models ----

model_mental  <- lm(pct_mental  ~ disadvantage_index, data = analysis_data)
model_obesity <- lm(pct_obesity ~ disadvantage_index, data = analysis_data)


# ---- 3.2 Robustness check: add tract-level controls ----
# Rationale: rule out confounding by population composition

model_mental_robust  <- lm(
  pct_mental  ~ disadvantage_index + log(TotalPopulation) + pct_renter,
  data = analysis_data
)
model_obesity_robust <- lm(
  pct_obesity ~ disadvantage_index + log(TotalPopulation) + pct_renter,
  data = analysis_data
)


# ---- 3.3 Robustness check: z-score index (equal-weight alternative) ----

analysis_data <- analysis_data %>%
  mutate(
    zscore_index = scale(pct_poverty)[, 1]        +
                   scale(pct_snap)[, 1]           +
                   scale(pct_no_hs)[, 1]          +
                   scale(pct_renter)[, 1]         +
                   scale(pct_uninsured)[, 1]      +
                   scale(log_pct_unemployed)[, 1] +
                   scale(log_pct_female_hh)[, 1]  +
                  -scale(log_median_income)[, 1]   # reversed: higher income = lower disadvantage
  )

model_mental_zscore  <- lm(pct_mental  ~ zscore_index, data = analysis_data)
model_obesity_zscore <- lm(pct_obesity ~ zscore_index, data = analysis_data)

# Compare R-squared across specifications
cat("=== Mental Health ===\n")
cat("PCA R2:     ", round(summary(model_mental)$r.squared,        4), "\n")
cat("Z-score R2: ", round(summary(model_mental_zscore)$r.squared, 4), "\n\n")
cat("=== Obesity ===\n")
cat("PCA R2:     ", round(summary(model_obesity)$r.squared,        4), "\n")
cat("Z-score R2: ", round(summary(model_obesity_zscore)$r.squared, 4), "\n")


# ---- 3.4 Publication-style regression tables ----

modelsummary(
  list(
    "Mental Health"        = model_mental,
    "Obesity"              = model_obesity,
    "Mental Health (Ctrl)" = model_mental_robust,
    "Obesity (Ctrl)"       = model_obesity_robust
  ),
  stars      = c("*" = 0.05, "**" = 0.01, "***" = 0.001),
  gof_map    = c("nobs", "r.squared", "adj.r.squared"),
  coef_rename = c(
    "disadvantage_index"   = "Disadvantage Index",
    "log(TotalPopulation)" = "log(Population)",
    "pct_renter"           = "Renter Rate"
  ),
  title  = "Table 1. OLS: Neighborhood Disadvantage and Health Outcomes",
  output = "regression_table.docx"
)


# ---- 3.5 Visualization ----

# Distribution of disadvantage index
ggplot(analysis_data, aes(x = disadvantage_index)) +
  geom_histogram(bins = 100, fill = "steelblue", color = "white", alpha = 0.8) +
  labs(
    title    = "Distribution of Neighborhood Disadvantage Index",
    subtitle = "PC1 from PCA on 8 ACS variables (n = 70,027 tracts)",
    x        = "Disadvantage Index (higher = more disadvantaged)",
    y        = "Count"
  ) +
  theme_minimal()

ggsave("fig1_disadvantage_distribution.png", width = 8, height = 5, dpi = 300)

# Scatter: disadvantage vs. mental health
ggplot(analysis_data, aes(x = disadvantage_index, y = pct_mental)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "lm", color = "red") +
  labs(
    title = "Disadvantage Index vs. Poor Mental Health",
    x     = "Disadvantage Index",
    y     = "% Poor Mental Health (Crude Prevalence)"
  ) +
  theme_minimal()

ggsave("fig2_disadvantage_mental_health.png", width = 8, height = 5, dpi = 300)
