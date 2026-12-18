# remove all existing objects ----------------
rm(list = ls())


# 1. load data ------------------------------------------------------

load(file = file.path("data", "objects_settings.rda"), verbose = T)

load(file = file.path("model", settings$scenName, "rebuild_condition_mse_objects.rda"), verbose = T)

BRPs <- readRDS(file = file.path("model", settings$scenName, "BRPs.rds"))

Btrig_used <- BRPs$MSYBtrig

# Fscan values (adapted from ref points)
# ranges from
info <- data.frame(Ftarg = seq(
  round(min(BRPs[,c("Fpa", "Fmsy")])*0.9, 2),
  round(min(BRPs[,c("Fpa", "Fmsy")])*2, 2),
  by = 0.02)
)
info$scen <- seq(nrow(info))
head(info)
dim(info)





# 2. required functions ------------------------------------------------------
source("utilities.R")

# with assessment error, no advice rule (Fmsy, Btrigger)
parFun_F0 <- function(x){
  library(mse)
  library(msemodules)
  library(FLasher)

  # monitor progress
	sink(file=outfile, append = TRUE)
		cat(paste(x, "of", nrow(info), "started @", Sys.time(), "\n"))
	sink()

  Ftarg <- info$Ftarg[x]

  # RUN until fy1, fishing down to equilibrium

  # thus, run MSE, but adapt HCR to Btrigger = 0
  mseargs <- list(iy = settings$iy, fy = settings$fy1,
  	data_lag = settings$data_lag, management_lag = settings$management_lag,
  	frq = 1)

  # SETUP standard ICES advice rule
  arule <- mpCtrl(list(
  	# (est)imation method: shortcut.sa + SSB deviances
  	est = mseCtrl(method = shortcut.sa_stf,
  		args = list(SSBdevs = sdevs$SSB*0+1, recyrs = settings$recyrs)), # *** SSBcv = 0
  	# hcr: hockeystick (fbar ~ ssb | lim, trigger, target, min)
  	hcr = mseCtrl(method = hockeystick.hcr,
  		args = list(lim = 0, trigger = 0, target = Ftarg, # *** trigger = 0
  			min = 0, metric = "ssb", output = "fbar")),
  	# (i)mplementation (sys)tem: tac.is (C ~ F) + F deviances
  	isys = mseCtrl(method=tac.is,
  		args = list(recyrs = settings$recyrs, fmin = 0, Fdevs = sdevs$F)) # *** Fcv (includes Fphi)
  ))

  # - RUN applying ICES advice rule
  advice <- mp(om, iem = iem, ctrl = arule, args = mseargs, parallel = FALSE)

  # RUN until fy2 (Ftarg = 0)
  mseargs2 <- list(iy = settings$fy1, fy = settings$fy2,
  	data_lag = settings$data_lag, management_lag = settings$management_lag,
  	frq = 1)

  arule2 <- arule
  attributes(arule2$hcr)$args$target <- 0.001 # overwrite target

  om2 <- om
  om2@stock[,ac(settings$iy:settings$fy1)] <- advice@om@stock[,ac(settings$iy:settings$fy1)]

  rm(advice)
  rm(om)

  advice2 <- mp(om2, iem = iem, ctrl = arule2, args = mseargs2, parallel = FALSE)


  # extract info
  # tracking(advice)
  res <- list(
    rec = rec(advice2@om@stock),
    fbar = fbar(advice2@om@stock),
    ssb = ssb(advice2@om@stock),
    landings = landings(advice2@om@stock),
    catch = catch(advice2@om@stock)
  )

  # monitor progress
	sink(file = outfile, append = TRUE)
		cat(paste(x, "of", nrow(info), "completed @", Sys.time(), "\n"))
	sink()

  return(res)

} # end of parFun_wErr_noAR





# with assessment error, ICES HCR
parFun_ICESHCR <- function(x){
	library(mse)
	library(msemodules)
	library(FLasher)

	# monitor progress
	sink(file=outfile, append = TRUE)
	cat(paste(x, "of", nrow(info), "started @", Sys.time(), "\n"))
	sink()

	Ftarg <- info$Ftarg[x]

	# RUN until fy1

	# thus, run MSE, but adapt HCR to Btrigger = 0
	mseargs <- list(iy = settings$iy, fy = settings$fy1,
		data_lag = settings$data_lag, management_lag = settings$management_lag,
		frq = 1)

	# SETUP standard ICES advice rule
	arule <- mpCtrl(list(
		# (est)imation method: shortcut.sa + SSB deviances
		est = mseCtrl(method = shortcut.sa_stf,
			args = list(SSBdevs = sdevs$SSB*0+1, recyrs = settings$recyrs)), # *** SSBcv = 0
		# hcr: hockeystick (fbar ~ ssb | lim, trigger, target, min)
		hcr = mseCtrl(method = hockeystick.hcr,
			args = list(lim = 0, trigger = 0, target = Ftarg, # *** trigger = 0
				min = 0, metric = "ssb", output = "fbar")),
		# (i)mplementation (sys)tem: tac.is (C ~ F) + F deviances
		isys = mseCtrl(method=tac.is,
			args = list(recyrs = settings$recyrs, fmin = 0, Fdevs = sdevs$F)) # *** Fcv (includes Fphi)
	))

	# - RUN applying ICES advice rule
	advice <- mp(om, iem = iem, ctrl = arule, args = mseargs, parallel = FALSE)

	# RUN until fy2 (Ftarg = 0)
	mseargs2 <- list(iy = settings$fy1, fy = settings$fy2,
		data_lag = settings$data_lag, management_lag = settings$management_lag,
		frq = 1)

	arule2 <- arule
	attributes(arule2$hcr)$args$target <- min(BRPs[,c("Fpa", "Fmsy")]) # overwrite target with Fmsy
	attributes(arule2$hcr)$args$trigger <- BRPs$MSYBtrig # overwrite trigger

	om2 <- om
	om2@stock[,ac(settings$iy:settings$fy1)] <- advice@om@stock[,ac(settings$iy:settings$fy1)]

	rm(advice)
	rm(om)

	advice2 <- mp(om2, iem = iem, ctrl = arule2, args = mseargs2, parallel = FALSE)


	# extract info
	# tracking(advice)
	res <- list(
		rec = rec(advice2@om@stock),
		fbar = fbar(advice2@om@stock),
		ssb = ssb(advice2@om@stock),
		landings = landings(advice2@om@stock),
		catch = catch(advice2@om@stock)
	)

	# monitor progress
	sink(file = outfile, append = TRUE)
	cat(paste(x, "of", nrow(info), "completed @", Sys.time(), "\n"))
	sink()

	return(res)

} # end of parFun_wErr_noAR



# 3. Run Fscan scenarios --------------------------------------------------

# 3.1. rebuild F = 0 ------

parFun <- get("parFun_F0")

# monitor progress file
outfile = "output_parFun_F0.txt"
unlink(outfile)

# only pass relevant ARGs to avoid memory cluttering
ARGS =  c("outfile", "om", "info", "sdevs", "iem",
  "settings", "BRPs", "shortcut.sa_stf")

# Set-up cluster and run
# ncores = 10
clusterType <- ifelse(Sys.info()["sysname"] == "Windows", "PSOCK", "FORK")
cl <- parallel::makeCluster(settings$ncores, type=clusterType) # set-up cluster
nn <- split(info$scen, info$scen) # indices for each iteration (used as "x" in the parFun)
parallel::clusterExport(cl, varlist = ARGS, envir = environment()) # export info to the cluster
t1 = Sys.time()
RES <- parLapply(cl = cl, X = nn, fun = parFun) # runs the function through each index in nn (index passed to "x" in parFun)
stopCluster(cl) # stops cluster
t2 = Sys.time()
time.taken1 = t2-t1

df1 <- lapply(as.list(seq(info$Ftarg)), function(x){
  tmp1 <- as.data.frame(RES[[x]]$ssb)
  tmp1$slot <- "ssb"
  tmp2 <- as.data.frame(RES[[x]]$landings)
  tmp2$slot <- "landings"
  tmp3 <- as.data.frame(RES[[x]]$catch)
  tmp3$slot <- "catch"
  tmp4 <- as.data.frame(RES[[x]]$rec)
  tmp4$slot <- "rec"
  tmp5 <- as.data.frame(RES[[x]]$fbar)
  tmp5$slot <- "fbar"
  tmp <- rbind(tmp1, tmp2, tmp3, tmp4, tmp5)
  tmp$Ftarg <- info$Ftarg[x]
  return(tmp)
})
df1 <- do.call("rbind", df1)
df1 <- tibble(df1)

beepr::beep()









# 3.2. rebuild w/ ICES HCR  ------

parFun <- get("parFun_ICESHCR")

# monitor progress file
outfile = "output_parFun_ICESHCR.txt"
unlink(outfile)

# only pass relevant ARGs to avoid memory cluttering
ARGS =  c("outfile", "om", "info", "sdevs", "iem",
	"settings", "BRPs", "shortcut.sa_stf")

# Set-up cluster and run
# ncores = 10
clusterType <- ifelse(Sys.info()["sysname"] == "Windows", "PSOCK", "FORK")
cl <- parallel::makeCluster(settings$ncores, type=clusterType) # set-up cluster
nn <- split(info$scen, info$scen) # indices for each iteration (used as "x" in the parFun)
parallel::clusterExport(cl, varlist = ARGS, envir = environment()) # export info to the cluster
t1 = Sys.time()
RES <- parLapply(cl = cl, X = nn, fun = parFun) # runs the function through each index in nn (index passed to "x" in parFun)
stopCluster(cl) # stops cluster
t2 = Sys.time()
time.taken1 = t2-t1


df2 <- lapply(as.list(seq(info$Ftarg)), function(x){
  tmp1 <- as.data.frame(RES[[x]]$ssb)
  tmp1$slot <- "ssb"
  tmp2 <- as.data.frame(RES[[x]]$landings)
  tmp2$slot <- "landings"
  tmp3 <- as.data.frame(RES[[x]]$catch)
  tmp3$slot <- "catch"
  tmp4 <- as.data.frame(RES[[x]]$rec)
  tmp4$slot <- "rec"
  tmp5 <- as.data.frame(RES[[x]]$fbar)
  tmp5$slot <- "fbar"
  tmp <- rbind(tmp1, tmp2, tmp3, tmp4, tmp5)
  tmp$Ftarg <- info$Ftarg[x]
  return(tmp)
})
df2 <- do.call("rbind", df2)

df2 <- tibble(df2)

beepr::beep()



# save results ----------------------------------------------------------


saveRDS(df1, file = file.path("model", settings$scenName, "sum_rebuild_F0.rds"))
saveRDS(df2, file = file.path("model", settings$scenName, "sum_rebuild_ICESHCR.rds"))

