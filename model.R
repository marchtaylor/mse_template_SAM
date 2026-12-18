# Run analysis, write model results

# Before:
# After:

# remove all existing objects ----------------
rm(list = ls())

library(icesTAF)

load(file = file.path("data", "objects_settings.rda"))

mkdir(file.path("model", settings$scenName))
save(settings, file = file.path("model", settings$scenName, "settings.rds")) # copy settings

source("model_01_propagate_stock.R")
source("model_02_srr_fits.R")
source("model_03_condition_mse.R")
source("model_04_run_mse.R")
source("model_05_rebuild_condition_mse.R")  # optional
source("model_06_rebuild_run_mse.R")  # optional


