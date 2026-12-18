

# remove all existing objects ----------------
rm(list = ls())

source("utilities.R")


# load stock object (and name it "stock")
tmp <- load("bootstrap/data/2026_fit.Rdata", verbose = T)
samfit <- get(tmp); rm(fit)

stock <- FLfse::SAM2FLStock(samfit, catch_estimate = T)
units(stock) <- standardUnits(stock)

source("config.R")
settings <- mget(intersect(config_settings, ls()))



# save  -------------------------------------------------------------------

save(stock, samfit, settings, file = file.path("data", "objects_settings.rda"))

