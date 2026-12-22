# ---
# title: results figures: gross and net effects of industry
# author: Mannfred Boehm
# created: 2026-12-14
# ---
#
# gross losses (the sum of negative effects), gross gains (the sum of positive effects) and the net
# (their sum), birds = 2 x males, obs - cf (negative = lost to industry). each a point with its 95%
# interval. after fig 1, each figure has a row for the total and one for each part (OL #9): direct
# (the bird models' response to the footprint covariates) and vegetation (the backfill). gross
# depends on the unit whose effects are summed; the finer the unit, the more offsetting it exposes,
# and the net never changes:
#   fig 1: the net, and gross over species, species x sector and species x sector x part (M birds)
#   sectors, all rows: each species' effect of the sector, or its part (as 04)
#   habitat groups and age classes, total row: the species with losses and with gains (95%
#     interval excludes 0), as 02 and 03; the net also holds the no-change species
#   habitat groups and age classes, part rows: each species' part, summed over sectors
# each category on its own relative scale, so the panels compare gross with net within it: sectors
# per km2 of footprint, groups as % of their no-industry population. the sectors' totals in birds
# span three orders of magnitude, so they go in a table.
# 95% intervals: +-1.96 se, species independent, from 14B's sds (as 00 and 04). none where one
# species' sectors are summed, as 14B has no covariance across sectors: the part rows of figs 3-4,
# fig 1's two finer units, and the table's all-sectors gross and parts.
# -> outputs/figures/fig1_netting.png, fig2_sector_intensity.png, fig3_habitat_groups.png,
#    fig4_age_classes.png
# -> outputs/table_sectors.csv: per sector and part, gross losses, gross gains and net (M birds, 95%
#    interval)
# -> outputs/figure_values.csv: every plotted value, with its units
# run from the RProject root after 01-04.

source(file.path("Rscripts", "misc", "results", "00_species.R"))

fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)

parts <- c(total = "Total", direct = "Direct part", vegetation = "Vegetation part")

# birds per species x sector x part, with sds
sxs <-
  read_csv(file.path(se_dir, "shapley_national.csv"), show_col_types = FALSE) |>
  filter(species %in% sp113) |>
  transmute(species, sector,
            total_b      = -2 * shapley_mean,            total_sd      = 2 * shapley_sd,
            direct_b     = -2 * shapley_direct_mean,     direct_sd     = 2 * shapley_direct_sd,
            vegetation_b = -2 * shapley_vegetation_mean, vegetation_sd = 2 * shapley_vegetation_sd) |>
  pivot_longer(-c(species, sector), names_to = c("part", ".value"), names_sep = "_")

# each species' parts, summed over sectors
sp_parts <-
  sxs |>
  filter(part != "total") |>
  group_by(species, part) |>
  summarise(b = sum(b), .groups = "drop")

# loss, gain and net in M birds, 95% intervals (none when sd is NA)
gross <- function(x, sd = NA, loss = x < 0, gain = x > 0) {
  sd <- rep_len(sd, length(x))
  ci <- function(i) { m <- sum(x[i]); se <- sqrt(sum(sd[i]^2)); c(m, m - 1.96 * se, m + 1.96 * se) / 1e6 }
  m  <- rbind(ci(loss), ci(gain), ci(TRUE))
  tibble(measure = c("loss", "gain", "net"), est = m[, 1], lo = m[, 2], hi = m[, 3])
}

# checks against 01-04's tables, which are rounded
same <- function(a, b, tol = 0.006) stopifnot(max(abs(a - b)) < tol)
wide <- function(d, id) pivot_wider(d, id_cols = all_of(id), names_from = c(part, measure), values_from = est)


# -----------------------
# plotting

ink   <- "black"
cols  <- c(loss = "#ec4647", net = ink, gain = "#257de0")
nudge <- c(loss = -0.22, net = 0, gain = 0.22)   # losses left of the net, gains right

# each estimate a point with its 95% interval; no species, no point
gross_plot <- function(d, title, xlab, ylab = "Effect of industry (millions of birds)") {
  d   <- filter(d, est != 0 | measure == "net")
  pts <- lapply(names(nudge), function(m) {
    pos <- position_nudge(x = nudge[[m]])
    list(geom_linerange(data = filter(d, measure == m), aes(ymin = lo, ymax = hi), position = pos,
                        linewidth = 0.6, na.rm = TRUE),
         geom_point(data = filter(d, measure == m), position = pos, shape = 21, colour = "white", size = 2.6, stroke = 0.6))
  })
  ggplot(mapping = aes(x = x, y = est, colour = measure, fill = measure)) +
    geom_blank(data = d) +   # x in the order of d's levels, whichever points are missing
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    pts +
    scale_colour_manual(values = cols, breaks = names(cols), labels = c("Gross losses", "Net", "Gross gains"),
                        name = "Estimate (95% interval)", aesthetics = c("colour", "fill")) +
    labs(title = title, x = xlab, y = ylab) +
    theme_classic(base_size = 10) +
    theme(text = element_text(colour = ink), axis.text = element_text(colour = ink),
          axis.line = element_line(colour = ink, linewidth = 0.3), axis.ticks = element_line(colour = ink, linewidth = 0.3),
          strip.background = element_blank(), strip.text = element_text(colour = ink, size = 9.5),
          panel.spacing.y = unit(10, "pt"),
          legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
          plot.title = element_text(size = 11), plot.title.position = "plot")
}

# a bracket over the first column's x labels
bracket <- function(p) {
  g   <- ggplotGrob(p)
  brk <- grid::linesGrob(x = grid::unit.c(unit(0, "npc") + unit(c(3, 3), "pt"), unit(1, "npc") - unit(c(3, 3), "pt")),
                         y = grid::unit.c(unit(1, "npc"), unit(1, "npc") - unit(c(4, 4), "pt"), unit(1, "npc")),
                         gp = grid::gpar(col = ink, lwd = 0.8))
  i   <- which(g$layout$name == "strip-b-1")
  g$grobs[[i]] <- gtable::gtable_add_grob(g$grobs[[i]], brk, t = 1, l = 1, clip = "off", z = Inf, name = "bracket")
  g
}

save <- function(p, name, width, height)
  ggsave(file.path(fig_dir, name), p, width = width, height = height, dpi = 300, bg = "white")


# -----------------------
# fig 1: what netting hides

units <- c(all = "All species\ntogether", species = "Each\nspecies", species_sector = "Each species\n× sector",
           species_sector_part = "Each species ×\nsector × part")
g_sp  <- gross(species$change, species$change_sd)
net   <- filter(g_sp, measure == "net")

f1 <-
  bind_rows(all                 = tibble(measure = c("loss", "gain"), est = c(min(net$est, 0), max(net$est, 0))),
            species             = g_sp,
            species_sector      = gross(sxs$b[sxs$part == "total"]),
            species_sector_part = gross(sxs$b[sxs$part != "total"]),
            .id = "unit") |>
  filter(measure != "net") |>
  bind_rows(expand_grid(unit = names(units), net)) |>   # the same net, whatever the unit
  mutate(x = factor(units[unit], levels = units))

same(filter(f1, unit == "species_sector", measure != "net")$est, c(-227.09, 251.53))   # sectors.csv's all row

lab1 <- function(m, hjust)
  geom_text(data = filter(f1, measure == m, est != 0), aes(label = sub("-", "−", sprintf("%+.0f", est))),
            nudge_x = nudge[[m]] + sign(nudge[[m]]) * 0.08, hjust = hjust, size = 3, colour = ink, show.legend = FALSE)
p1 <- gross_plot(f1, "Net change hides gross losses and gains", "Effects summed within") + lab1("loss", 1) + lab1("gain", 0)
save(p1, "fig1_netting.png", 5.5, 4.2)


# -----------------------
# sectors: per km2 of footprint (fig 2), and in birds (table)

sec_all <- read_csv(file.path(out_dir, "sectors.csv"), show_col_types = FALSE)
sec     <- filter(sec_all, sector != "all") |> arrange(desc(footprint_km2))   # in order of extent
ity     <- read_csv(file.path(out_dir, "sector_intensity.csv"), show_col_types = FALSE)
sec$shapley_km2 <- ity$shapley_km2[match(sec$sector, ity$sector)]

sector_names <- c(roads = "Roads", crop = "Crop", pasture = "Pasture", built = "Built", rail = "Rail",
                  dam_and_associated_reservoir = "Dams and\nreservoirs", mines = "Mines", oil_gas = "Oil and\ngas")

birds <-
  sxs |>
  group_by(sector, part) |>
  reframe(gross(b, sd)) |>
  mutate(part = factor(part, names(parts)))

t <- left_join(sec, wide(birds, "sector"), by = "sector")
same(t$total_loss, t$loss_M); same(t$total_gain, t$gain_M); same(t$total_net, t$net_M)
same(t$direct_net, t$direct_M); same(t$vegetation_net, t$vegetation_M)

# per km2 of land, overlaps split equally among sectors (04's shapley km2)
f2 <- mutate(birds, across(c(est, lo, hi), ~ .x * 1e6 / sec$shapley_km2[match(sector, sec$sector)]))

t <- left_join(ity, wide(f2, "sector"), by = "sector") |> filter(sector != "all")
same(t$total_loss, t$loss, 0.06); same(t$total_gain, t$gain, 0.06); same(t$total_net, t$net, 0.06)

lab2 <- setNames(paste0(sector_names[sec$sector], "\n", scales::comma(sec$shapley_km2 / 1e3, accuracy = 1)), sec$sector)
p2   <-
  gross_plot(mutate(f2, x = factor(lab2[sector], levels = lab2)),
             "Gross and net effects of each sector per km² of footprint",
             "Sector (land footprint, overlaps split among sectors, thousand km²)",
             "Effect of industry (birds per km²)") +
  facet_grid(rows = vars(part), labeller = labeller(part = parts))
save(p2, "fig2_sector_intensity.png", 7, 7.5)

# all sectors: gross over species x sector, the net's interval from each species' total
all_sec <-
  sxs |>
  group_by(part) |>
  reframe(gross(b)) |>
  mutate(sector = "all")
all_sec[all_sec$part == "total" & all_sec$measure == "net", c("lo", "hi")] <- net[, c("lo", "hi")]
t <- wide(all_sec, "sector") |> left_join(sec_all, by = "sector")
same(c(t$total_net, t$direct_net, t$vegetation_net), c(t$net_M, t$direct_M, t$vegetation_M))

f1d         <- function(x) sprintf("%.1f", round(x, 1) + 0)   # + 0: no "-0.0"
fmt         <- function(est, lo, hi) if_else(is.na(lo), f1d(est), paste0(f1d(est), " (", f1d(lo), " to ", f1d(hi), ")"))
table_names <- gsub("\n", " ", c(sector_names, all = "All sectors"))

bind_rows(birds, all_sec) |>
  mutate(value = fmt(est, lo, hi), part = as.character(part)) |>
  pivot_wider(id_cols = c(sector, part), names_from = measure, values_from = value) |>
  arrange(factor(sector, c(sec$sector, "all")), factor(part, names(parts))) |>
  transmute(sector_name = table_names[sector],
            footprint_thousand_km2 = round(sec_all$footprint_km2[match(sector, sec_all$sector)] / 1e3),
            part = parts[part], gross_losses_M = loss, gross_gains_M = gain, net_M = net) |>
  rename(sector = sector_name) |>
  write_csv(file.path(out_dir, "table_sectors.csv"))


# -----------------------
# figs 3-4: habitat groups and forest age classes, % of each group's no-industry population

# total row by species outcome, part rows by the sign of each species' part
by_group <- function(cat, lab) {
  stopifnot(setequal(cat, names(lab)))
  n   <- table(cat)[names(lab)]
  pop <- tapply(species$no_industry, cat, sum)
  sp  <- mutate(species, cat = cat)
  bind_rows(sp |> group_by(cat) |> reframe(gross(change, change_sd, outcome == "loss", outcome == "gain")) |>
              mutate(part = "total"),
            sp_parts |> left_join(select(sp, species, cat), by = "species") |> group_by(cat, part) |> reframe(gross(b))) |>
    mutate(part = factor(part, names(parts)),
           pop  = as.vector(pop[cat]),
           x    = factor(paste0(lab[cat], "\nn = ", n[cat]), levels = paste0(lab, "\nn = ", n)),
           col  = factor(if_else(cat == "non-forest", " ", "Forest species"), c("Forest species", " ")))
}

# the tables' M birds and net %, then to % (intervals scaled by the population, which 14B's sds
# allow; 14C's divide each sample by its own total)
check_pct <- function(f, tab, key) {
  t <- read_csv(file.path(out_dir, tab), show_col_types = FALSE) |>
    filter(.data[[key]] != "all") |>
    left_join(wide(f, c("cat", "pop")), by = setNames("cat", key))
  same(t$total_loss, t$loss_M); same(t$total_gain, t$gain_M); same(t$total_net, t$net_M)
  same(100 * t$total_net * 1e6 / t$pop, t$net_pct)
  mutate(f, across(c(est, lo, hi), ~ 100 * .x * 1e6 / pop))
}

group_plot <- function(f, title, xlab, name, width) {
  p <- gross_plot(f, title, xlab, "Effect of industry (% of no-industry population)") +
    facet_grid(part ~ col, scales = "free_x", space = "free_x", switch = "x", labeller = labeller(part = parts)) +
    theme(strip.placement = "outside", strip.switch.pad.grid = unit(2, "pt"),
          strip.text.x = element_text(margin = margin(7, 0, 2, 0)))
  save(bracket(p), name, width, 7.5)
}

habitats <- c(conifer = "Conifer", deciduous = "Deciduous", mixedwood = "Mixedwood",
              `forest no type` = "No type", `non-forest` = "Non-forest")
f3 <- check_pct(by_group(species$group, habitats), "habitat_groups.csv", "group")
group_plot(f3, "Gross and net effects of industry by habitat group", "Habitat group",
           "fig3_habitat_groups.png", 6)

ages <- c(young = "Young\n< 40 y", mature = "Mature\n40–80 y", old = "Old\n80–150 y", `v-old/old` = "Old to very\nold, ~150 y",
          `very old` = "Very old\n> 150 y", `forest no age class` = "No age\nclass", `non-forest` = "Non-forest")
age <- read_csv(file.path(out_dir, "species_age_class.csv"), show_col_types = FALSE)
f4  <- check_pct(by_group(coalesce(age$age_class[match(species$species, age$species)], "non-forest"), ages),
                 "age_classes.csv", "age_class")
group_plot(f4, "Gross and net effects of industry by preferred forest age", "Preferred forest age",
           "fig4_age_classes.png", 7.5)


# -----------------------
# plotted values

bind_rows(fig1_netting          = mutate(f1, category = unit, part = "total", measured_in = "M birds"),
          fig2_sector_intensity = mutate(f2, category = sector, measured_in = "birds per km2"),
          fig3_habitat_groups   = mutate(f3, category = cat, measured_in = "% of no-industry population"),
          fig4_age_classes      = mutate(f4, category = cat, measured_in = "% of no-industry population"),
          .id = "figure") |>
  transmute(figure, part = as.character(part), category, measure, across(c(est, lo, hi), ~ round(.x, 2)), measured_in) |>
  write_csv(file.path(out_dir, "figure_values.csv"), na = "")
