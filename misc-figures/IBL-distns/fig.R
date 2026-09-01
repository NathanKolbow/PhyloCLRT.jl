setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
library(tidyverse)
library(ggplot2)
library(cowplot)

df <- read.csv("dist_data.csv") %>%
	filter(x <= 3) %>%
	mutate(
		whichQ = if_else(whichQ == "Q1", "Major Quartet", "Minor Quartet"),
		from = if_else(from == "bal", "Balanced Quartet", if_else(from == "cat", "Caterpillar Quartet", "2-cycle Network"))
	)

pal <- c("#ff1e56", "#f9c942", "#1e90ff")
p <- ggplot(df, aes(x = x, y = logf, linetype = whichQ, color = from)) +
	geom_line() +
	theme_bw() +
	labs(
		x = "t",
		y = "log f(t)",
		linetype = "",
		color = ""
	) +
	scale_color_manual(
		values = c("2-cycle Network"=pal[1], "Caterpillar Quartet"=pal[2], "Balanced Quartet"=pal[3])
	) +
	scale_x_continuous(expand=c(0, 0)) +
	scale_y_continuous(expand=c(0, 0.15))
p

pdf("distns.pdf", width=5, height=3)
p
dev.off()
