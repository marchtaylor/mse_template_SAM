# remove all existing objects ----------------
rm(list = ls())

# 1. load data ------------------------------------------------------


load(file = "data/objects_settings.rda", verbose = T)

load(file = file.path("model", settings$scenName, "condition_mse_objects.rda"), verbose = T)
BRPs <- readRDS(file = file.path("model", settings$scenName, "BRPs.rds"))

df1 <- readRDS(file = file.path("model", settings$scenName, "sum_wErr_noAR.rds"))
df3 <- readRDS(file = file.path("model", settings$scenName, "sum_wErr_wAR.rds"))
advice_noErr_noAR <- readRDS(file = file.path("model", settings$scenName, "advice_noErr_noAR.rds"))


# 2. summary figs ------------------------------------------------------------

## yield curves ----
L <- as.list(c("wErr_noAR", "wErr_wAR"))
RES <- lapply(L, function(x){

  if(x == "wErr_noAR"){
    df.x <- get("df1")
  }
  if(x == "wErr_wAR"){
    df.x <- get("df3")
  }

  newdat.x <- tibble(data.frame(Ftarg = seq(min(df.x$Ftarg), max(df.x$Ftarg), by = 1e-3), scen = x))
  yvars <- c("landings", "ssb")
  for(i in seq(yvars)){
    yvar <- yvars[i]
    agg <- aggregate(data ~ Ftarg, data = df.x,
    	subset = slot == yvar & year %in% ((settings$fy-settings$ey+1):settings$fy), FUN = quantile, prob = c(0.05, 0.5, 0.95))
    agg <- as.data.frame(cbind(agg[,1], agg[,-1]))
    names(agg) <- c("Ftarg", "q05", "q50", "q95")
    spl05 <- smooth.spline(x = agg$Ftarg, y = agg$q05)
    spl50 <- smooth.spline(x = agg$Ftarg, y = agg$q50)
    spl95 <- smooth.spline(x = agg$Ftarg, y = agg$q95)

    var <- paste(yvar, "q05", sep = "_")
    newdat.x <- newdat.x |> mutate(!!var := predict(spl05, x = Ftarg)$y)
    var <- paste(yvar, "q50", sep = "_")
    newdat.x <- newdat.x |> mutate(!!var := predict(spl50, x = Ftarg)$y)
    var <- paste(yvar, "q95", sep = "_")
    newdat.x <- newdat.x |> mutate(!!var := predict(spl95, x = Ftarg)$y)
  }

  return(newdat.x)
})

res <- tibble(do.call("rbind", RES))
res <- res |> mutate(
  scenario = case_when(
    scen %in% c("wErr_noAR") ~ "wErr_noAR (Fmsy, Bmsy)",
    scen %in% c("wErr_wAR") ~ "wErr_wAR (Fpa)"
  )
)
curveRes <- res

Frps <- as.data.frame(t(BRPs[, c("Fmsy", "Fpa")]))
Frps$var <- factor(rownames(Frps), levels = c("Fmsy", "Fpa"))
names(Frps) <- c("value", "var")
Flabel <- paste(Frps$var, sprintf("%.3f", Frps$value), sep = " = ", collapse = "\n")

Brps <- as.data.frame(t(BRPs[, c("Bmsy", "MSYBtrig", "Blim", "Bpa")]))
Brps$var <- factor(rownames(Brps), levels = c("Bmsy", "MSYBtrig", "Blim", "Bpa"))
names(Brps) <- c("value", "var")
Blabel <- paste(Brps$var, sprintf("%.0f", Brps$value), sep = " = ", collapse = "\n")


p1 <- ggplot(res) +
  aes(x = Ftarg, y = landings_q50, ymin = landings_q05, ymax = landings_q95,
    group = scenario, col = scenario, fill = scenario) +
  geom_ribbon(alpha = 0.2, lty = 0) +
  geom_line() +
  geom_vline(data = Frps, mapping = aes(xintercept = value, linetype = var), linewidth = 0.2, show.legend = F) +
  annotate("label", x = Inf, y = Inf, label = Flabel, hjust = 1.1, vjust = 1.1, size = 3) +
  labs(x = expression(bar(F)), y = "Landings [t]") +
  theme_bw()
# p1

p2 <- ggplot(res) +
  aes(x = Ftarg, y = ssb_q50, ymin = ssb_q05, ymax = ssb_q95,
    group = scenario, col = scenario, fill = scenario) +
  geom_ribbon(alpha = 0.2, lty = 0) +
  geom_line() +
  geom_vline(data = Frps, mapping = aes(xintercept = value, linetype = var), linewidth = 0.2) +
  geom_hline(data = Brps, mapping = aes(yintercept = value, linetype = var), linewidth = 0.2) +
  annotate("label", x = Inf, y = Inf, label = Blabel, hjust = 1.1, vjust = 1.1, size = 3) +
  labs(x = expression(bar(F)), y = "SSB [t]") +
  theme_bw()
# p2

p <- (p1 / p2) + plot_layout(guides = 'collect', axes = "collect")
# p

fname <- file.path("output", settings$scenName, "yield+ssb~Fscan.png")
png(fname, width = 6, height = 5, units = "in", res = 400)
print(p)
dev.off()

## add target reference points ----

BRPs <- BRPs |> mutate(Ftarg = round(min(Fmsy, Fpa), 3))

BRPs$Btarg <- curveRes |>
	filter(Ftarg == BRPs$Ftarg, scenario == "wErr_noAR (Fmsy, Bmsy)") |>
	pull(ssb_q50) |> round()
BRPs


## stock summary at Fmsy ----------
load(file = file.path("model", settings$scenName, "stock_it.rda"))
(ran1 <- range(stock_it))
(ran2 <- range(advice_noErr_noAR@om@stock))

stock_it <- window(stock_it, end = ran2["maxyear"])
stock_it[,ac(ran2["minyear"]:ran2["maxyear"])] <- advice_noErr_noAR@om@stock

ptmp <- plot(stock_it)@data
ptmp <- tibble(ptmp)
medLine <- ptmp |> group_by(year, qname) |>
  summarise(data = median(data, na.rm = TRUE)) |>
  ungroup()

itLine <- ptmp |> filter(iter %in% 1:5, year >= ran2["minyear"])

p <- plot(stock_it) +
  scale_fill_manual(values = 8) +
  geom_line(data = itLine, mapping = aes(color = iter), show.legend = F) +
  geom_line(data = medLine) +
  labs(title = "Stock summary (Ftarget = Fmsy)") +
  scale_x_continuous(expand = c(0,0)) +
  theme_bw()
# p

fname <- file.path("output", settings$scenName, "stock_sum_at_Fmsy.png")
png(fname, width = 7, height = 6, units = "in", res = 400)
print(p)
dev.off()



## risk --------------------------------------------------------------------

# pcalc <- function(SSB, Blim){
#   # annual probability of SSB < Blim
#   annP <- apply(SSB, 1, function(x){mean(x < Blim)})
#   # Ps
#   P1 <- mean(annP)
#   P2 <- mean(apply(SSB, 2, function(x){max(x < Blim)}))
#   P3 <- max(annP)
#   return(list(P1 = P1, P2 = P2, P3 = P3))
# }

df_blim <- data.frame(blim = c(om@sr@params["b"]), iter = ac(seq(c(om@sr@params["b"]))))
df3a <- df3 |> left_join(df_blim)
df3a <- df3a |> mutate(unsafe = if_else(slot == "ssb", data < blim, NA))

tmp1 <- df3a |> filter(slot == "ssb", year %in% ((settings$fy-settings$ey+1):settings$fy)) |> group_by(Ftarg, year) |>
  summarise(annP = mean(data < blim)) |> ungroup() |>
  group_by(Ftarg) |> summarise(prob1 = mean(annP), prob3 = max(annP))

tmp2 <- df3a |> filter(slot == "ssb", year %in% ((settings$fy-settings$ey+1):settings$fy)) |> group_by(Ftarg, iter) |>
  summarise(prob = max(data < blim)) |> ungroup() |>
  group_by(Ftarg) |> summarise(prob2 = mean(prob)) |> ungroup()
plot(tmp2)

tmp <- tmp1 |> left_join(tmp2)
tmp <- tmp |> pivot_longer(cols = -1, names_to = "risk_type", values_to = "value")
tmp


newdat <- data.frame(Ftarg = seq(0, max(df3$Ftarg), by = 0.001), risk_type = "prob3")
newdat$value <- with(subset(tmp, risk_type == "prob3"), approx(x = Ftarg, y = value, xout = newdat$Ftarg, rule = 2))$y
(Fpa <- newdat |> group_by(risk_type) |> summarise(Fpa = max(Ftarg[value < 0.05])) |> pull(Fpa))
Flabel <- paste("Fpa (Prob3)", sprintf("%.3f", Fpa), sep = " = ", collapse = "\n")


p <- ggplot(tmp) + aes(x = Ftarg, y = value, group = risk_type, colour = risk_type) +
  geom_hline(yintercept = 0.05, lty = 3, col = 2) +
  geom_vline(xintercept = Fpa, lty = 3) +
  geom_line() +
  geom_point(size = 1) +
  annotate("label", x = Fpa, y = Inf, label = Flabel, hjust = 1.1, vjust = 1.1, size = 3) +
  theme_bw()

fname <- file.path("output", settings$scenName, "risk_type~Fscan.png")
png(fname, width = 5, height = 3.5, units = "in", res = 400)
print(p)
dev.off()



# 3. Save results -------------------------

saveRDS(BRPs, file = file.path("output", settings$scenName, "BRPs_plus.rds"))
