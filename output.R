# Extract results of interest, write CSV output tables

# Before:
# After:

library(icesTAF)

mkdir("output")

# make scenario-specific output folder
load(file = "data/objects_settings.rda", verbose = T)
mkdir(file.path("output", settings$scenName))



source("output_01_refpts_summary.R")
source("output_02_rebuild_summary.R") # optional


