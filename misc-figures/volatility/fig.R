setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
library(tidyverse)
library(patchwork)
library(latex2exp)
library(tikzDevice)

fulldf <- read.csv("volatile-plotting-data.csv") %>%
	arrange(x) %>%
	mutate(d2logf = sign(d2logf) * sqrt(abs(d2logf)))


rough_logf_title <- TeX("$\\ell_{joint}$")
rough_dlogf_title <- TeX("$\\frac{d}{dt_1}\\ell_{joint}$")
rough_d2logf_title <- TeX("$\\frac{d^2}{dt_1^2}\\ell_{joint}$")
smooth_logf_title <- TeX("$\\tilde{f_\\epsilon}(\\textbf{X},t|{N})$")
smooth_dlogf_title <- TeX("$\\frac{d}{dt_1}\\tilde{f_\\epsilon}(\\textbf{X},t|{N})$")
smooth_d2logf_title <- TeX("$\\frac{d^2}{dt_1^2}\\tilde{f_\\epsilon}(\\textbf{X},t|{N})$")

##################### Without smoothing #####################
df <- fulldf %>%
	filter(eps == 0.0) %>%
	mutate(
		discontdyid = 0,
		discontd2yid = 0,
		dyemptypoint = FALSE,
		d2yemptypoint = FALSE
	)

dyid <- 0
d2yid <- 0
for(i in 2:nrow(df)) {
	if(df$dlogf[i] < df$dlogf[i-1]) {
		dyid <- dyid + 1
		df$dyemptypoint[i] <- TRUE
	}
	if(df$d2logf[i] < df$d2logf[i-1]) {
		d2yid <- d2yid + 1
		df$d2yemptypoint[i] <- TRUE
	}
	df$discontdyid[i] <- dyid
	df$discontd2yid[i] <- d2yid
}

py <- ggplot(df, aes(x = x, y = logf)) +
	geom_line() +
	theme_bw() +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0.05)) +
	ggtitle(rough_logf_title) +
	labs(x = "Edge Length", y = "")

pdy <- ggplot(df, aes(x = x, y = dlogf, group = discontdyid)) +
	geom_line() +
	geom_point(data = filter(df, dyemptypoint), shape = "o", size = 2) +
	theme_bw() +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0)) +
	ggtitle(rough_dlogf_title) +
	labs(x = "Edge Length", y = "")

pd2y <- ggplot(df, aes(x = x, y = d2logf, group = discontd2yid)) +
	geom_line() +
	geom_point(data = filter(df, d2yemptypoint), shape = "o", size = 2) +
	theme_bw() +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0)) +
	ggtitle(rough_d2logf_title) +
	labs(x = "Edge Length", y = "")

prough <- py + pdy + pd2y + plot_layout(axes = "collect")


##################### With smoothing #####################
df <- fulldf %>%
	group_by(eps) %>%
	arrange(x) %>%
	mutate(
		prevdlogf = lag(dlogf, default=0),
		prevd2logf = lag(d2logf, default=0),

		dydiscont = if_else(eps == 0.0, dlogf < prevdlogf, FALSE),
		d2ydiscont = if_else(eps == 0.0, d2logf < prevd2logf, FALSE),

		dydiscontid = sapply(row_number(), function(r) sum(dydiscont[1:r])),
		d2ydiscontid = sapply(row_number(), function(r) sum(d2ydiscont[1:r]))
	) %>%
	ungroup()
pal <- c("#ff1e56", "#f9c942", "#1e90ff")
epsbreaks <- c(0, 0.1, 0.5, 1.0)

py <- ggplot(df, aes(x = x, y = logf, color = eps, group = eps)) +
	geom_line() +
	geom_line(data = filter(df, eps == 0.0), aes(x = x, y = logf), color = "black", linewidth = 0.5, inherit.aes = FALSE) +
	scale_color_gradientn(colors = pal, values=epsbreaks) +
	theme_bw() +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0.15)) +
	ggtitle(smooth_logf_title) +
	labs(x = "Edge Length", y = "", color = "Smoothing ϵ")

pdy <- ggplot(df, aes(x = x, y = dlogf, color = eps, group = interaction(eps, dydiscontid))) +
	geom_line() +
	geom_line(data = filter(df, eps == 0.0), aes(x = x, y = dlogf, group = dydiscontid), color = "black", linewidth = 0.5, inherit.aes = FALSE) +
	geom_point(data = filter(df, eps == 0.0 & dydiscont), aes(x = x, y = dlogf), color = "black", inherit.aes = FALSE, shape = "o", size=2) +
	scale_color_gradientn(colors = pal, values=epsbreaks) +
	theme_bw() +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0)) +
	ggtitle(smooth_dlogf_title) +
	labs(x = "Edge Length", y = "", color = "Smoothing ϵ")

ogylims <- c(max(df$d2logf)^2, -min(df$d2logf)^2)
ymin <- -1250
ybreaks <- -seq(0, abs(ymin), length.out=6)
ylabs <- ybreaks
ybreaks <- -sqrt(abs(c(ybreaks)))
# ybreaks <- c(0, -25, -35, -43, -50)

pd2y <- ggplot(df, aes(x = x, y = d2logf, color = eps, group = interaction(eps, d2ydiscontid))) +
	geom_line() +
	geom_line(data = filter(df, eps == 0.0), aes(x = x, y = d2logf, group = d2ydiscontid), color = "black", linewidth = 0.5, inherit.aes = FALSE) +
	geom_point(data = filter(df, eps == 0.0 & d2ydiscont), aes(x = x, y = d2logf), color = "black", inherit.aes = FALSE, shape = "o", size=2) +
	scale_color_gradientn(colors = pal, values=epsbreaks) +
	theme_bw() +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0.5), breaks=ybreaks, labels=ylabs) +
	ggtitle(smooth_d2logf_title) +
	labs(x = "Edge Length", y = "", color = "Smoothing ϵ")

psmooth <- py + pdy + pd2y + plot_layout(axes = "collect", guides = "collect")



# Save the plots
ggsave("volatile_joint.pdf", plot=prough, device=cairo_pdf, width=8, height=3.25)
ggsave("volatile_joint_smooth.pdf", plot=psmooth, device=cairo_pdf, width=8, height=3.25)

# Then: manually fix subplot titles with the TexText extension for InkScape and fit doc to contents to crop