# ---
# title: VATH zero-footprint surveys, every matched check in one figure
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# the matched density ratio (zero-footprint / matched disturbed surveys, 90% location bootstrap)
# under each control, read from the outputs of vath_{pressures,local,streams,season}.R and the
# 2026-11-05 matched_ratio table (its "all five footprint covariates at 0" row is left out: it used
# the scrambled CCNL_1km, PR2). no recomputation.
# -> outputs/VATH_zero_footprint_checks.png
# run from the RProject root: Rscript Rscripts/misc/vath_investigation/zero_footprint_surveys/vath_checks_figure.R

library(ggplot2)
library(gtable)

out_dir <- file.path("Rscripts", "misc", "vath_investigation", "zero_footprint_surveys", "outputs")
rd      <- function(f) read.csv(file.path(out_dir, paste0("VATH_zero_footprint_", f, ".csv")))


# -----------------------
# rows: csv, label in the csv, label on the figure, group

pick <- list(
  list("matched_ratio", "Also within 100 m of elevation", "paired surveys (covariates + elevation)", "baseline"),
  list("matched_ratio", "Habitat and climate only (no elevation)", "without elevation limit", "A. sparse data, elevation and roadside stops"),
  list("matched_ratio", "Low elevation third (94-998 m)", "below 1,000 m", "A. sparse data, elevation and roadside stops"),
  list("matched_ratio", "Middle elevation third (1001-1289 m)", "1,000 to 1,290 m", "A. sparse data, elevation and roadside stops"),
  list("matched_ratio", "High elevation third (1291-2543 m)", "above 1,290 m", "A. sparse data, elevation and roadside stops"),
  list("matched_ratio", "Without the 22 roadside BBS stops", "remove 22 BBS surveys with zero footprint", "A. sparse data, elevation and roadside stops"),
  list("streams", "BC Z, usual 5 of BC D", "BC surveys, with pairing", "B. rivers and streams"),
  list("streams", "BC Z, 5 of 20 nearest in stream distance", "BC surveys, paired by distance to a stream", "B. rivers and streams"),
  list("by_pressure", "Road at the cell", "disturbed surveys with roads", "C. pressure type at the disturbed surveys"),
  list("by_pressure", "No road at the cell", "disturbed surveys without roads", "C. pressure type at the disturbed surveys"),
  list("by_pressure", "Forestry, no road", "forestry, no road", "C. pressure type at the disturbed surveys"),
  list("by_pressure", "Population, lights or navigable water only", "pop., lights, or nav. water only", "C. pressure type at the disturbed surveys"),
  list("by_pressure", "No navigable-water score", "no nav. water", "C. pressure type at the disturbed surveys"),
  list("by_pressure", "CanHF_1km < 2", "low footprint only (CanHF_1km < 2)", "C. pressure type at the disturbed surveys"),
  list("season", "Same week: limited", "same week", "D. date, time, method"),
  list("season", "Same hour after sunrise: limited", "same hour", "D. date, time, method"),
  list("season", "Same sensor: limited", "same method", "D. date, time, method"),
  list("season", "Z surveyed 1-15 June, usual 5", "zero-footprint surveys from 1-15 June", "D. date, time, method"),
  list("season", "Z surveyed 16 June-15 July, usual 5", "zero-footprint surveys from 16 June-15 July", "D. date, time, method"),
  list("locality", "Within 5 km: limited", "within 5 km", "E. place, year, project, observer"),
  list("locality", "Within 25 km: limited", "within 25 km", "E. place, year, project, observer"),
  list("by_pressure", "Within 3 years", "within 3 years", "E. place, year, project, observer"),
  list("locality", "Same project: limited", "same project", "E. place, year, project, observer"),
  list("matched_ratio", "Inside can10 only (no buffer)", "inside can10 only (no buffer)", "E. place, year, project, observer"),
  list("season", "Same observer: limited", "same observer", "E. place, year, project, observer"))

tabs <- lapply(setNames(nm = unique(sapply(pick, `[[`, 1))), rd)
R <- do.call(rbind, lapply(pick, function(p) {
  r <- tabs[[p[[1]]]]
  r <- r[r$label == p[[2]], ]
  stopifnot(nrow(r) == 1)
  data.frame(group = p[[4]], lab = p[[3]], ratio = r$ratio, q05 = r$q05, q95 = r$q95)
}))


# -----------------------
# figure: checks along x, grouped by brackets under the axis labels

ink <- "black"; axis_c <- "#c3c2b7"; surf <- "#fcfcfb"; mark <- "#9999CC"
lim <- c(0.18, 1.8)
R$group <- factor(R$group, levels = unique(R$group))
n_g     <- table(R$group)
levels(R$group) <- sapply(levels(R$group), function(g) paste(strwrap(g, max(15, 5 * n_g[[g]] + 1)), collapse = "\n")) # wrap to the group's width
R$lab   <- factor(R$lab, levels = R$lab)

p <- ggplot(R, aes(lab, ratio)) +
  geom_errorbar(aes(ymin = q05, ymax = q95), width = 0, linewidth = 0.8, colour = mark) +
  geom_point(size = 2.8, colour = surf, fill = mark, shape = 21, stroke = 0.6) +
  geom_text(aes(y = q95, label = sprintf("%.2f", ratio)), vjust = -0.7, size = 2.9, colour = ink) +
  geom_text(data = data.frame(group = factor(tail(levels(R$group), 1), levels = levels(R$group))), aes(x = Inf, y = 1), inherit.aes = FALSE,
            label = "Equal\ndensity", hjust = -0.15, size = 2.9, colour = ink, lineheight = 0.9) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x", switch = "x") +
  scale_y_log10(breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.6), limits = lim, expand = expansion(0)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "VATH density at zero-footprint surveys /\nat matched disturbed surveys (log scale)") +
  theme_minimal(base_size = 10) +
  theme(plot.background = element_rect(fill = surf, colour = NA), panel.grid = element_blank(),
        text = element_text(colour = ink), axis.text = element_text(colour = ink),
        axis.text.x = element_text(angle = 70, hjust = 1, vjust = 1, size = 7.5),
        axis.line.y = element_line(colour = ink, linewidth = 0.4), axis.ticks.y = element_line(colour = ink, linewidth = 0.4),
        strip.placement = "outside", strip.switch.pad.grid = unit(3, "pt"),
        strip.text = element_text(colour = ink, face = "bold", size = 8.5, lineheight = 0.95, margin = margin(9, 0, 2, 0)),
        panel.spacing.x = unit(5, "pt"), plot.margin = margin(8, 40, 6, 10))

# equal-density line across every panel and the gaps between them; brackets under each group's labels
g   <- ggplotGrob(p)
pn  <- g$layout[grep("^panel", g$layout$name), ]
yn  <- unit(-log10(lim[1]) / diff(log10(lim)), "npc")
g   <- gtable_add_grob(g, grid::segmentsGrob(0, yn, 1, yn, gp = grid::gpar(col = axis_c, lwd = 0.5 * .pt)),
                       t = min(pn$t), l = min(pn$l), r = max(pn$r), z = 0.5, clip = "off", name = "equal")
brk <- grid::linesGrob(x = grid::unit.c(unit(0, "npc") + unit(c(3, 3), "pt"), unit(1, "npc") - unit(c(3, 3), "pt")),
                       y = grid::unit.c(unit(1, "npc"), unit(1, "npc") - unit(c(4, 4), "pt"), unit(1, "npc")),
                       gp = grid::gpar(col = ink, lwd = 0.8))
for (i in grep("^strip-b", g$layout$name)) g$grobs[[i]] <- gtable_add_grob(g$grobs[[i]], brk, t = 1, l = 1, clip = "off", z = Inf, name = "bracket")
f <- file.path(out_dir, "VATH_zero_footprint_checks.png")
ggsave(f, g, width = 12, height = 8, dpi = 200, bg = surf, device = ragg::agg_png)
cat("wrote", f, "\n")
