# ---
# title: results tables: the reported species and their change
# author: Mannfred Boehm
# created: 2026-12-14
# ---
#
# sourced by the other results scripts. one row per reported species (113): change in birds
# (2 x males: sexes evenly split), obs - cf (negative = lost to industry), its 95% interval, and
# its outcome: loss or gain when the interval excludes 0, else no change. habitat group from 14D.
# c2d's 14C tables carry 90% quantiles only, so their 95% interval is mean +- 1.96 sd (14B's sd).
# also group_table(): losses, gains and net by any grouping of the species.
# run from the RProject root.

library(tidyverse)

se_dir  <- file.path("data", "derived_data", "sector_effects")
out_dir <- file.path("Rscripts", "misc", "results", "outputs")
dir.create(out_dir, showWarnings = FALSE)

sp113 <- readLines(file.path("Rscripts", "species_113.txt"))
sp113 <- sp113[!grepl("^#", sp113) & nzchar(sp113)]

nat <-
  read_csv(file.path(se_dir, "shapley_national.csv"), show_col_types = FALSE) |>
  filter(species %in% sp113)

s <-
  read_csv(file.path(se_dir, "results_summary.csv"), show_col_types = FALSE) |>
  filter(species %in% sp113) |>
  left_join(distinct(nat, species, sd = total_HF_impact_sd), by = "species")

if (!"change_q025" %in% names(s))
  s <- mutate(s, change_q025 = change - 1.96 * sd, change_q975 = change + 1.96 * sd,
              change_pct_q025 = 100 * change_q025 / without_industry,
              change_pct_q975 = 100 * change_q975 / without_industry)

species <-
  s |>
  left_join(read_csv(file.path("data", "raw_data", "species_names.csv"), show_col_types = FALSE), by = "species") |>
  left_join(read_csv(file.path("data", "raw_data", "anna_data", "master_species_list.csv"), show_col_types = FALSE) |>
              select(species, group), by = "species") |>
  transmute(species, common_name, group,
            observed     = 2 * observed,
            no_industry  = 2 * without_industry,
            change       = 2 * change,
            change_lo95  = 2 * change_q025,
            change_hi95  = 2 * change_q975,
            change_sd    = 2 * sd,
            pct          = change_pct,
            pct_lo95     = change_pct_q025,
            pct_hi95     = change_pct_q975,
            outcome      = case_when(change_hi95 < 0 ~ "loss", change_lo95 > 0 ~ "gain", TRUE ~ "no change"))
stopifnot(nrow(species) == 113, !anyNA(species))


# -----------------------
# losses, gains and net by group

# M birds and 95% interval of a sum over species (species independent)
total <- function(x, nm) {
  m  <- sum(x$change) / 1e6
  se <- sqrt(sum(x$change_sd^2)) / 1e6
  setNames(tibble(m, m - 1.96 * se, m + 1.96 * se), paste0(nm, c("_M", "_lo95", "_hi95")))
}

top3 <- function(x) paste(x$common_name[seq_len(min(3, nrow(x)))], collapse = "; ")

# one row per group and an "all" row. losses and gains sum the species whose outcome is a loss
# or a gain; shares are of all species' losses or gains; net is every species in the group, and
# its % is of the group's no-industry population
group_table <- function(d, by, levels) {
  one <- function(x, g) {
    l <- filter(x, outcome == "loss") |> arrange(change)
    w <- filter(x, outcome == "gain") |> arrange(desc(change))
    bind_cols(tibble(!!by := g, n_species = nrow(x), n_loss = nrow(l), n_gain = nrow(w),
                     n_no_change = sum(x$outcome == "no change")),
              total(l, "loss"), tibble(loss_share_pct = 100 * sum(l$change) / sum(d$change[d$outcome == "loss"])),
              total(w, "gain"), tibble(gain_share_pct = 100 * sum(w$change) / sum(d$change[d$outcome == "gain"])),
              total(x, "net"),  tibble(net_pct = 100 * sum(x$change) / sum(x$no_industry),
                                       top_losses = top3(l), top_gains = top3(w)))
  }
  bind_rows(lapply(levels, function(g) one(d[d[[by]] == g, ], g)), one(d, "all")) |>
    mutate(across(where(is.double), ~ round(.x, 2)))
}
