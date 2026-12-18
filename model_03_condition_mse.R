# remove all existing objects ----------------
rm(list = ls())


# set seed ----------------------------------------------------------------

set.seed(54321)

# required functions ------------------------------------------------------
source("utilities.R")


# load data and settings ----------------------------------------------------------------

load(file = "data/objects_settings.rda", verbose = T)

load(file = file.path("model", settings$scenName, "stock_it.rda"), verbose = T)
load(file = file.path("model", settings$scenName, "srr_fits_srpars.rda"), verbose = T)




# - CONSTRUCT OM ----------------
# GENERATE future deviances: lognormal autocorrelated **
if(settings$use_rhologRec){
  rhologRec <- srpars$rho
}else{
  rhologRec <- srpars$rho
  rhologRec[] <- 0
}

srdevs <- rlnormar1(sdlog = srpars$sigmaR,
  rho = rhologRec,
  years = seq(settings$dy, settings$fy),
  bias.correct = FALSE)

# visualize
p <- plot(srdevs) +
  geom_line(data = subset(as.data.frame(srdevs), iter %in% ac(11:15)),
    mapping = aes(x = year, y = data, group = iter))
# p

# BUILD FLom ------------------

om <- FLom(stock = stock_it,
	# refpts = refpts,
	model = 'mixedsrr',
  params = srpars, deviances = srdevs)

# SETUP om future: average of last 3 years **
om <- fwdWindow(om, end = settings$fy)

# RESAMPLE forecast year slots with Eqsim definitions ---------------
## catchability / selectivity ----------
uiter <- seq(settings$it)

if(!settings$sel_const){ # sample years if not const mean value used
  for(i in uiter){
    samp.yrs <- sample(x = settings$sel_years, size = length(settings$iy:settings$fy), replace = T)
    om@stock@harvest[, ac(settings$iy:settings$fy),,,,i] <- om@stock@harvest[,ac(samp.yrs),,,,i]
  }
}else{ # const mean value used
  for(i in uiter){
    mean.yrs <- sel_years
    om@stock@harvest[, ac(settings$iy:settings$fy),,,,i] <-
    	apply(om@stock@harvest[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)
  }
}

## ind weight (stock, landings, discards) and biological slots ----------
if(!settings$bio_const){ # sample years if not const mean value used
  for(i in uiter){
    samp.yrs <- sample(x = settings$bio_years, size = length(settings$iy:settings$fy), replace = T)

    om@stock@mat[, ac(settings$iy:settings$fy),,,,i] <- om@stock@mat[,ac(samp.yrs),,,,i]
    om@stock@m[, ac(settings$iy:settings$fy),,,,i] <- om@stock@m[,ac(samp.yrs),,,,i]
    om@stock@stock.wt[, ac(settings$iy:settings$fy),,,,i] <- om@stock@stock.wt[,ac(samp.yrs),,,,i]

    om@stock@landings.wt[, ac(settings$iy:settings$fy),,,,i] <- om@stock@landings.wt[,ac(samp.yrs),,,,i]
    om@stock@discards.wt[, ac(settings$iy:settings$fy),,,,i] <- om@stock@discards.wt[,ac(samp.yrs),,,,i]

    om@stock@landings.n[, ac(settings$iy:settings$fy),,,,i] <- om@stock@landings.n[,ac(samp.yrs),,,,i] / om@stock@catch.n[,ac(samp.yrs),,,,i]
    om@stock@discards.n[, ac(settings$iy:settings$fy),,,,i] <- 1 - om@stock@landings.n[, ac(settings$iy:settings$fy),,,,i]
  }
}else{ # const mean value used
  for(i in uiter){
    mean.yrs <- settings$bio_years

    om@stock@mat[, ac(settings$iy:settings$fy),,,,i] <- apply(om@stock@mat[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)
    om@stock@m[, ac(settings$iy:settings$fy),,,,i] <- apply(om@stock@m[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)

    om@stock@stock.wt[, ac(settings$iy:settings$fy),,,,i] <- apply(om@stock@stock.wt[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)
    om@stock@landings.wt[, ac(settings$iy:settings$fy),,,,i] <- apply(om@stock@landings.wt[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)
    om@stock@discards.wt[, ac(settings$iy:settings$fy),,,,i] <- apply(om@stock@discards.wt[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)

    om@stock@landings.n[, ac(settings$iy:settings$fy),,,,i] <- apply(om@stock@landings.n[,ac(mean.yrs),,,,i] / om@stock@catch.n[,ac(mean.yrs),,,,i], MARGIN = c(1,3,4,5,6), mean, na.rm = TRUE)
    om@stock@discards.n[, ac(settings$iy:settings$fy),,,,i] <- 1 - om@stock@landings.n[, ac(settings$iy:settings$fy),,,,i]
  }
}


# SET stochastic rec dy
rec(stock(om))[, ac(settings$dy)] <- rec(om)[1, ac(settings$dy)] * srdevs[, ac(settings$dy)]

# PROJECT forward for iy assumption
ctrl <- fwdControl(
  data.frame(
    year = c(settings$iy),
    value = c(1),
    quant = c("f"),
    relYear = c(settings$dy)
  )
)
om <- fwd(om, control = ctrl)

plot(om)



# F and SSB deviances
# shortcut_devs2 <- function(om, Fcv = 0.212, Fphi = 0.423, SSBcv = 0, SSBphi = 0){
#   devs <- FLQuants(
#     F = rlnormar1(rho = Fphi, years = dimnames(om)$year, n = dims(om)$iter,
#       meanlog = 0, sdlog = Fcv, bias.correct = FALSE),
#     SSB = rlnormar1(rho = 0, years = dimnames(om)$year, n = dims(om)$iter,
#       meanlog = 0, sdlog = SSBcv, bias.correct = FALSE))
#   return(devs)
# }
# sdevs <- shortcut_devs2(om, Fcv = Fcv, Fphi = Fphi, SSBcv = SSBcv)

sdevs <- shortcut_devs(om, Fcv = settings$Fcv, Fphi = settings$Fphi, SSBcv = settings$SSBcv, SSBphi = 0, bias.correct = F)
plot(sdevs$F); mean(sdevs$F)
plot(sdevs$SSB); mean(sdevs$SSB)


# - CONSTRUCT iem, implementation error module not used
iem <- FLiem(method = noise.iem,
  args = list(noise = rlnorm(settings$it, rec(om) %=% 0, 0)))


# - SAVE

save(om, iem, sdevs, file = file.path("model", settings$scenName, "condition_mse_objects.rda"))


