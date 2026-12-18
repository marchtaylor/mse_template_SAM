
# required functions ------------------------------------------------------

source("bootstrap/initial/software/functions/genTimeFn.R")


# scenario name -----------------------------------------------------------
scenName <- "srr2004_bio5_sel5"

# get objects -------------------------------------------------------------
DIMS <- dims(stock)
RANGE <- range(stock)

# Blim definition (here, "Empirical Blim" based on mean of three lowest SSB capable of median recruitment or higher)
srObj <- as.FLSR(stock, model = "bevholt")
Blim <- ssb(srObj)[, rec(srObj) > median(rec(srObj))] |> c() |> sort() |> head(3) |> mean()

# settings ----------------------------------------------------------------
# Fscan levels
Fscan <- seq(0, 0.8, by = 0.02)
length(Fscan)

# NUMBER of cores
# set high for use on cluster
# (e.g. number of Fscan levels which can be run in parallel)
ncores <- 41 # detectCores()/2

# ITERATIONS
it <- 500

# PROJECTION years
ny <- 35


# EVALUATION years - number of terminal projections years to evaluate for reference points
ey <- 10
if(ey > ny){stop("Number of evaluation years, ey, must be smaller than numver of projection years, ny")}

# DATA year - last one
dy <- RANGE["maxyear"]

# INTERMEDIATE year
iy <- RANGE["maxyear"] + 1

# FINAL year
fy <- dy + ny


# rebuilding years - extended period following fy
# generation time

genTime <- genTimeFn(stock)
genTime <- ceiling(median(tail(c(genTime),10)))


fy1 <- dy + 20
fy2 <- fy1 + genTime*5


# lags
data_lag <- 1
management_lag <- 1

# assessment error
Fcv <- 0.212
Fphi <- 0.423
SSBcv <- 0

# stock recruitment settings
recrLag <- RANGE["min"]
srr_years <- (2004 - recrLag) : dy # refers to range of ssb and recr years
srr_models <- "segreg3"
use_rhologRec <- TRUE

bio_const <- FALSE
bio_years <- (dy-4):dy

sel_const <- FALSE
sel_years <- (dy-4):dy

# stf (isys - implementation system) settings
recyrs <- 10 # number of recent year recruitment values to resample for short-term forecast



