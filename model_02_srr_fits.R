# remove all existing objects ----------------
rm(list = ls())

# data files ----------------------------------------------------------------
load("data/objects_settings.rda", verbose = T)

# model settings files ----------------------------------------------------------------
settings
# list2env(settings, envir = .GlobalEnv)

# propagated stock file ----------------------------------------------------------------
load(file = file.path("model", settings$scenName, "stock_it.rda"), verbose = T)



# stock-recruitment relationship(s) ------------------------------------

SRmods <- settings$srr_models #c("bevholt", "ricker", "segreg3")
SRmods <- tolower(SRmods)
SRmodsAdj <- replace(SRmods, SRmods == "segreg3", "segreg")

# truncate to srr years
stkSRyrs <- stock[,ac(settings$srr_years)]

# Define single B_empirical (Bemp)
tmp <- as.FLSR(stock, model = "segreg")
Bemp <-  ssb(tmp)[, rec(tmp) > median(rec(tmp))] |> c() |> sort() |> head(3) |> mean()

# Determine SSB years averaged for empirical Blim
tmp2 <- as.data.frame(ssb(tmp), drop = T)
tmp2 <- tmp2 |> rename(ssb = data)
tmp2 <- tmp2 |> mutate(yearRec = year + settings$recrLag)

tmp3 <- as.data.frame(rec(tmp), drop = T)
tmp3 <- tmp3 |> rename(rec = data, yearRec = year)

dftmp <- tmp2 |> left_join(tmp3)
dftmp <- dftmp |> filter(rec > median(rec))
dftmp <- dftmp[order(dftmp$ssb),]
dftmp <- head(dftmp, 3)
round(mean(dftmp$ssb))
sort(dftmp$year)


# fit one iteration
if("segreg3" %in% SRmods){
  srpars <- bootstrapSR(stkSRyrs, iters = 1,
    models = SRmodsAdj, method = "best", Blim = Bemp,
    s = 0.7, s.logitsd = 0.4)
}else{
  srpars <- bootstrapSR(stkSRyrs, iters = 1,
    models = SRmodsAdj, method = "best",
    s = 0.7, s.logitsd = 0.4)
}


# expand srpars to iters
dim(srpars)
srpars <- propagate(srpars, settings$it)
dim(srpars)


# fit to each stock iteration (FLSRTMB) ---------------------------------------------------


parFun <- function(i){
  library(FLCore)
  library(FLSRTMB)

  # stk_i <- as.FLStock.sam(samfit_unc[[i]])
  stk_i <- iter(stock_it, i)
  sr_i <- as.FLSR(stk_i, model = SRmodsAdj) # temporary for calc of Bemp_i

  # Type 5 Blim: average of lowest 3 SSB resulting in R > median(R)
  # KEY: Taken from entire time series (WKBGAD)
  Bemp_i <-  ssb(sr_i)[, rec(sr_i) > median(rec(sr_i))] |> c() |> sort() |> head(3) |> mean()

  # Truncate historical time series for fitting SR
  trunc_stk <- stk_i[,ac(settings$srr_years)]

  # Fit SR
  if("segreg3" %in% SRmods){
    srpars_i <- bootstrapSR(trunc_stk, iters = 1,
      models = SRmodsAdj, method = "best", Blim = Bemp_i,
      s = 0.7, s.logitsd = 0.4)
  }else{
    srpars_i <- bootstrapSR(trunc_stk, iters = 1,
      models = SRmodsAdj, method = "best",
      s = 0.7, s.logitsd = 0.4)
  }

  # return
  return(srpars_i)
}


# only pass relevant ARGs to avoid memory cluttering
ARGS =  c("stock_it", "SRmods", "SRmodsAdj", "settings")

# Set-up cluster and run
clusterType <- ifelse(Sys.info()["sysname"] == "Windows", "PSOCK", "FORK")
cl <- parallel::makeCluster(settings$ncores, type=clusterType) # set-up cluster
nn <- split(seq(settings$it), seq(settings$it)) # indices for each iteration (used as "x" in the parFun)
parallel::clusterExport(cl, varlist = ARGS, envir = environment()) # export info to the cluster
t1 = Sys.time()
RES <- parLapply(cl = cl, X = nn, fun = parFun) # runs the function through each index in nn (index passed to "x" in parFun)
stopCluster(cl) # stops cluster
t2 = Sys.time()
time.taken1 = t2-t1

# put results in srpars
for(i in seq(settings$it)){
  srpars@.Data[,i] <- RES[[i]]
}

class(srpars)
# plot(srpars)
srpars_redraw_FLSRTMB <- srpars



# save --------------------------------------------------------------------

save(srpars, file = file.path("model", settings$scenName, "srr_fits_srpars.rda"))




