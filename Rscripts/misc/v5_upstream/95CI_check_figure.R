# ---
# title: do aligned offsets move V5's population estimates outside their 95% interval?
# author: Mannfred Boehm
# created: November 23, 2026
# ---
#
# national 2020 population of the 55 priority species, per bootstrap: V5's published estimate
# (95CI_check_predict.R) and V5 refitted with each survey's own offset (95CI_check_retune.R, TUNE=0).
# aligned = refit in the affected BCRs + V5 in the rest, summed bootstrap by bootstrap; the BCRs
# BAM withheld are dropped from both. a species passes when its aligned mean lies inside V5's
# bootstrap 95% interval (2.5-97.5%); the same check is repeated per refitted species x BCR
# -> 95CI_check_outputs/95CI_check_summary.csv, 95CI_check_summary_bcr.csv, 95CI_check.png,
#    95CI_check_can12.png, 95CI_check_bcr_panels.png (the other BCRs with species outside)
# run from the project root, after pulling offset_test/ci_check/observed_*.csv and
# offset_test/v5settings_matched/summary/population.csv into 95CI_check_outputs/

library(dplyr)
library(ggplot2)
library(patchwork)
library(readxl)

out_dir     <- "Rscripts/misc/v5_upstream/95CI_check_outputs"
species_vec <- scan("Rscripts/misc/v5_upstream/species_priority55.txt", what = "", comment.char = "#", quiet = TRUE)


# -----------------------
# per-BCR bootstraps, V5 and aligned

withheld <-
  read_excel("data/raw_data/ModelReleaseDecisions.xlsx", sheet = "remove") |>
  filter(grepl("^can", region)) |>
  transmute(species = spp, bcr = region)

refit <- read.csv(file.path(out_dir, "v5settings_matched_population.csv"))

bcr_boots <-
  file.path(out_dir, paste0("observed_", species_vec, ".csv")) |>
  lapply(read.csv) |>
  bind_rows() |>
  anti_join(withheld, by = c("species", "bcr")) |>
  left_join(select(refit, species, bcr, boot, birds_aligned), by = c("species", "bcr", "boot")) |>
  mutate(birds_aligned = coalesce(birds_aligned, birds))   # BCRs not refitted carry no misaligned offset


# -----------------------
# national totals and the 95% check

check_95 <- function(grouped) {
  grouped |>
    summarise(v5_mean      = mean(v5),
              v5_lo        = quantile(v5, 0.025),
              v5_hi        = quantile(v5, 0.975),
              aligned_mean = mean(aligned),
              aligned_lo   = quantile(aligned, 0.025),
              aligned_hi   = quantile(aligned, 0.975),
              pct_shift    = 100 * (aligned_mean / v5_mean - 1),
              boots_up     = sum(aligned > v5),
              .groups      = "drop") |>
    mutate(inside = aligned_mean >= v5_lo & aligned_mean <= v5_hi) |>
    arrange(desc(abs(pct_shift)))
}

national <-
  bcr_boots |>
  group_by(species, boot) |>
  summarise(v5 = sum(birds), aligned = sum(birds_aligned), .groups = "drop")

summary_tab <- national |> group_by(species) |> check_95()

write.csv(summary_tab, file.path(out_dir, "95CI_check_summary.csv"), row.names = FALSE)
message(sum(summary_tab$inside), " of ", nrow(summary_tab), " species inside V5's 95% interval")
print(as.data.frame(filter(summary_tab, !inside)), row.names = FALSE)


# -----------------------
# the same check per refitted BCR

mismatch <-
  read.csv(file.path(out_dir, "v5settings_matched_tuning_vs_v5.csv")) |>
  select(species, bcr, pct_rows_other_offset = pct_rows_other_offset_boots)

summary_bcr <-
  bcr_boots |>
  semi_join(refit, by = c("species", "bcr")) |>
  rename(v5 = birds, aligned = birds_aligned) |>
  group_by(species, bcr) |>
  check_95() |>
  mutate(birds_shift = aligned_mean - v5_mean) |>
  left_join(mismatch, by = c("species", "bcr"))

write.csv(summary_bcr, file.path(out_dir, "95CI_check_summary_bcr.csv"), row.names = FALSE)
message(sum(summary_bcr$inside), " of ", nrow(summary_bcr), " species x BCRs inside V5's 95% interval")


# -----------------------
# figures: every bootstrap as % difference from its species' V5 mean, so all species share one axis;
# V5 left of each species, aligned right

pct_of_v5 <- function(birds, v5_mean) 100 * (birds / v5_mean - 1)

# n_slots: spread the species evenly over the width of n_slots species, so panels share one mark size
plot_check <- function(boots, tab, y_title, y_by = NULL, n_slots = NULL) {
  set.seed(1)
  n_x      <- nrow(tab)
  x_of     <- setNames(if (is.null(n_slots)) seq_len(n_x) else 0.5 + (seq_len(n_x) - 0.5) * n_slots / n_x, tab$species)
  v5_means <- setNames(tab$v5_mean, tab$species)
  x_lim    <- if (!is.null(n_slots)) c(0.1, n_slots + 0.9)

  points <-
    bind_rows(transmute(boots, species, estimate = "V5 (published)", birds = v5, side = -0.2),
              transmute(boots, species, estimate = "aligned offsets", birds = aligned, side = 0.2)) |>
    mutate(x = x_of[species] + side + runif(n(), -0.08, 0.08),
           pct = pct_of_v5(birds, v5_means[species]),
           estimate = factor(estimate, levels = c("V5 (published)", "aligned offsets")))

  checks <-
    tab |>
    mutate(x = x_of[species],
           v5_lo_pct = pct_of_v5(v5_lo, v5_mean),
           v5_hi_pct = pct_of_v5(v5_hi, v5_mean),
           aligned_lo_pct = pct_of_v5(aligned_lo, v5_mean),
           aligned_hi_pct = pct_of_v5(aligned_hi, v5_mean))

  ggplot() +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_point(data = points, aes(x, pct, colour = estimate), size = 0.7, alpha = 0.5) +
    geom_errorbar(data = checks, aes(x = x - 0.2, ymin = v5_lo_pct, ymax = v5_hi_pct),
                  colour = "#CC79A7", width = 0.3, linewidth = 0.4) +
    geom_errorbar(data = checks, aes(x = x + 0.2, ymin = aligned_lo_pct, ymax = aligned_hi_pct,
                                     linetype = "aligned mean and 95% interval"),
                  colour = "#0072B2", width = 0.3, linewidth = 0.4) +
    geom_segment(data = checks, aes(x = x + 0.05, xend = x + 0.35, y = pct_shift, yend = pct_shift),
                 colour = "#0072B2", linewidth = 0.8) +
    scale_colour_manual(values = c("V5 (published)" = "#CC79A7", "aligned offsets" = "#56B4E9"), name = NULL) +
    scale_linetype_manual(values = "solid", name = NULL) +
    scale_x_continuous(breaks = x_of, labels = names(x_of), limits = x_lim,
                       expand = if (is.null(n_slots)) expansion(add = 0.6) else expansion(0)) +
    scale_y_continuous(breaks = if (is.null(y_by)) waiver() else seq(-100, 200, by = y_by),
                       labels = scales::label_percent(scale = 1, style_positive = "plus")) +
    labs(x = NULL, y = y_title) +
    guides(colour   = guide_legend(order = 1, override.aes = list(size = 2, alpha = 1)),
           linetype = guide_legend(order = 2, override.aes = list(colour = "#0072B2", linewidth = 0.8))) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "inside",
          legend.position.inside = c(0.98, 0.98),
          legend.justification = c(1, 1),
          legend.direction = "vertical",
          legend.box = "vertical",
          legend.box.just = "left")
}

p <- plot_check(national, summary_tab, "Population relative to V5's mean", 20)
ggsave(file.path(out_dir, "95CI_check.png"), p, width = 14, height = 6, dpi = 300, bg = "white")

# per BCR: the species outside V5's 95% interval there
plot_bcr <- function(b, y_title, y_by = NULL, n_slots = NULL) {
  tab <- summary_bcr |> filter(bcr == b, !inside)
  boots <-
    bcr_boots |>
    filter(bcr == b, species %in% tab$species) |>
    rename(v5 = birds, aligned = birds_aligned)
  plot_check(boots, tab, y_title, y_by, n_slots)
}

p_can12 <- plot_bcr("can12", "can12 population relative to V5's mean", y_by = 10)
ggsave(file.path(out_dir, "95CI_check_can12.png"), p_can12, width = 7, height = 6, dpi = 300, bg = "white")

panel_bcrs <- c("can14", "can9", "can10", "can13", "can40", "can81")
n_slots <- summary_bcr |> filter(bcr %in% panel_bcrs, !inside) |> count(bcr) |> pull(n) |> max()
panels <- lapply(panel_bcrs, \(b) {
  plot_bcr(b, "Population relative to V5's mean", n_slots = n_slots) +
    labs(title = b) +
    if (b != tail(panel_bcrs, 1)) theme(legend.position = "none")   # legend in the last panel only
})

p_panels <- wrap_plots(panels, nrow = 2) + plot_layout(axis_titles = "collect")
ggsave(file.path(out_dir, "95CI_check_bcr_panels.png"), p_panels, width = 14, height = 9, dpi = 300, bg = "white")
