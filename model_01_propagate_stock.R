
# remove all existing objects ----------------
rm(list = ls())


# required functions ------------------------------------------------------
source("utilities.R")

# data files ----------------------------------------------------------------
load("data/objects_settings.rda")

# model settings files ----------------------------------------------------------------
settings

# redraw stock from SAM uncertainty ---------------------------------------
set.seed(1234) # set seed

# Compute process residuals
samfit0 <- get.procres.sdrep(samfit, getJointPrecision=TRUE)

# Custom function to generate parameter uncertainty
samfit_unc <- SAM.uncertainty(samfit0, n = settings$it, use_fast_mvrnorm = TRUE)

# expand stock to iters
stock_it <- propagate(stock, settings$it)
dim(stock_it)

for(i in seq(settings$it)){
  stk_i <- FLfse::SAM2FLStock(samfit_unc[[i]], catch_estimate = T)
  iter(stock_it, i) <- stk_i
  print(paste(i, "of", settings$it, "is finished"))
}


# plot(stock_it)


# save --------------------------------------------------------------------

save(stock_it, file = file.path("model", settings$scenName, "stock_it.rda"))

