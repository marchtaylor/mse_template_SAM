# remove all existing objects ----------------
rm(list = ls())

# 1. load data ------------------------------------------------------


load(file = "data/objects_settings.rda", verbose = T)

BRPs <- readRDS(file = file.path("output", settings$scenName, "BRPs_plus.rds"))




# rebuilding time ----------------------------------------------------------

df1r <- readRDS(file = file.path("model", settings$scenName, "sum_rebuild_F0.rds"))
df2r <- readRDS(file = file.path("model", settings$scenName, "sum_rebuild_ICESHCR.rds"))

# BTARG <- BRPs$MSYBtrig
targName <- "Btarg"
BTARG <- BRPs[,targName]

# the following statistic tracks the median SSB for differing starting points,
# and calculates the rebuilding time needed to surpass the biomass target
dfsum1 <- tibble(df1r) |>
	filter(slot == "ssb", year >= settings$fy1) |>
	summarise(
		ssb = median(data),
		.by = c(year, Ftarg)
	) |>
	mutate(
		time = year - settings$fy1,
		rebuilt = ssb > BTARG
	)
dfsum1a <- dfsum1 |>
	summarise(
		start_ssb = ssb[year == settings$fy1],
		Trebuild = if (any(rebuilt)) min(time[rebuilt]) else NaN,
		.by = Ftarg)

dfsum2 <- tibble(df2r) |>
	filter(slot == "ssb", year >= settings$fy1) |>
	summarise(
		ssb = median(data),
		.by = c(year, Ftarg)
	) |>
	mutate(
		time = year - settings$fy1,
		rebuilt = ssb > BTARG
	)

dfsum2a <- dfsum2 |>
	summarise(
		start_ssb = ssb[year == settings$fy1],
		Trebuild = if (any(rebuilt)) min(time[rebuilt]) else NaN,
		.by = Ftarg
	)

tmp1 <- dfsum1a |> mutate(HCR = c("F=0"))
tmp2 <- dfsum2a |> mutate(HCR = c("ICES"))
tmp <- tmp1 |> full_join(tmp2)
# tmp <- tmp |> filter(Trebuild > 0)

ref <- tibble(refpt = names(BRPs), value = unlist(BRPs)) |>
	filter(refpt %in% c("Blim", "MSYBtrig", "Btarg")) |>
	mutate(refpt = factor(refpt, levels = c("Blim", "MSYBtrig", "Btarg")))

tmp <- tmp |>
	arrange(HCR, start_ssb)

p <- ggplot(tmp) + aes(x = Trebuild, y = start_ssb, group = HCR, shape = HCR, color = HCR) +
	geom_vline(xintercept = 1:4 * settings$genTime,	linewidth = 1, color = "grey90") +
	geom_hline(yintercept = BTARG,  linewidth = 3, colour = 3, alpha = 0.5) +
	geom_hline(data = ref, aes(yintercept = value, linetype = refpt)) +
	geom_line(linewidth = 1) +
	geom_point(size = 2) +
	scale_color_brewer(palette = "Set1") +
	scale_x_reverse(limits = c(max(tmp$Trebuild, na.rm = TRUE), 0),
		expand = expansion(mult = c(0.05, 0)),
		sec.axis = dup_axis(breaks = 1:4 * settings$genTime, labels = 1:4,
			name = "Generation time [y]")	) +
	scale_y_continuous(limits = c(0, NA),	expand = expansion(mult = c(0, 0.05))) +
	labs(x = bquote(T[rebuild]~.(paste0("(to ", targName, ") [y]"))),
		y = "Equilibrium SSB (median) [t]") +
	theme_bw()
p

fname <- file.path("output", settings$scenName, "Trebuild~SSB.png")
png(fname, width = 6, height = 4.5, units = "in", res = 400)
print(p)
dev.off()

