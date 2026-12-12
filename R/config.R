#---------------------------------------------------------------
# Name:        config (swash package)
# Purpose:     Configuration parameters for the swash package
# Author:      Thomas Wieland 
#              ORCID: 0000-0001-5168-9846
#              mail: geowieland@googlemail.com
# Version:     1.0.5
# Last update: 2026-12-12 12:26
# Copyright (c) 2025-2026 Thomas Wieland
#---------------------------------------------------------------


# Required packages:
library(sf)
library(spdep)
library(sfdep)
library(zoo)
library(strucchange)
library(lubridate)


# Package name and version:
package_name <- "swash"
swash_package_version <- "3.1.1"
package_title <- "swash: Health Geography Toolbox for Model-Based Analysis of Infections Panel Data"

# Class description texts:
infpan_description <- "Infections Panel Data"
nbmatrix_description <- "Neighborhood matrix with spatial statistics"

# Columns description texts in class infpan:
cases_col_description = "Cases"

# Additional data columns:
permitted_other_cols <- c(
  "R_t", 
  # Effective reproduction number
  "Cum. cases", 
  # Cumulative cases
  "Incidence", 
  # Incidence (per xxx pop)
  "Population",
  # Population size of the region
  "Roll. mean",
  # Rolling mean of cases
  "Roll. sum"
  # Rolling sum of cases
)

permitted_cols <-
  c(
    cases_col_description,
    permitted_other_cols
  )

# Descriptions of model-based analyses in the infpan class
model_descriptions <- 
  list(
    "sbm" = "Swash-Backwash Model of the Single Epidemic Wave",
    "loggrowth" = "Logistic Growth Model",
    "expgrowth" = "Exponential Growth Model",
    "gengrowth" = "Generalized Growth Model",
    "hawkes" = "Hawkes Process",
    "breaksgrowth" = "Time Series Model with Breakpoints"
  )

# Descriptions mapping of spatial statistics in the infpan and nbmatrix classes
spatial_statistics_descriptions <-
  list(
    "nbstat" = "Statistic of all neighboring regions",
    "nbcount" = "Number of neighboring regions",
    "moran" = "Global Moran's I statistic",
    "getisord" = "Global Getis-Ord statistic",
    "gstar" = "Local Getis-Ord Gi* statistic",
    "local_moran" = "Local Moran's I Statistic"
  )

# Descriptions mapping of columns in result data frame of function sfdep::local_gstar_perm
gstar_df_colnames <-
  c(
    "gi_star" = "Local Gi*",
    "cluster" = "Cluster category",
    "e_gi" = "Expected",
    "var_gi" = "Variance",
    "std_dev" = "Std. Dev.",
    "p_value" = "p",
    "p_sim" = "p sim.",
    "p_folded_sim" = "p folded sim.",
    "skewness" = "Skewness",
    "kurtosis" = "Kurtosis"
  )

# Descriptions mapping of columns in result data frame of function sfdep::local_moran
local_moran_df_colnames <-
  c(
    "ii" = "Local I",
    "eii" = "Expected",
    "var_ii" = "Variance",
    "z_ii" = "Z value",
    "p_ii" = "p",
    "p_ii_sim" = "p sim.",
    "p_folded_sim" = "p folded sim.",
    "skewness" = "Skewness",
    "kurtosis" = "Kurtosis",
    "mean" = "Mean"
  )