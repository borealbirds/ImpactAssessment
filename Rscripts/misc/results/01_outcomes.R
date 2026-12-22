# ---
# title: results tables: change per species, and species by outcome
# author: Mannfred Boehm
# created: 2026-12-14
# ---
#
# -> outputs/species_change.csv: each species' observed and no-industry birds, change (birds and
#    % of the no-industry population) with 95% intervals, outcome and habitat group
# -> outputs/outcomes.csv: species with losses, gains and no change: how many, their summed
#    change (M birds, 95% interval), and the mean and median % change across them
# run from the RProject root.

source(file.path("Rscripts", "misc", "results", "00_species.R"))


# -----------------------
# per species

species |>
  arrange(pct) |>
  mutate(across(c(observed:change_sd), round), across(pct:pct_hi95, ~ round(.x, 2))) |>
  write_csv(file.path(out_dir, "species_change.csv"))


# -----------------------
# by outcome

one <- function(x, o)
  bind_cols(tibble(outcome = o, n_species = nrow(x), pct_species = 100 * nrow(x) / nrow(species)),
            total(x, "change"),
            tibble(mean_pct = mean(x$pct), median_pct = median(x$pct)))

outcomes <-
  bind_rows(lapply(c("loss", "gain", "no change"), function(o) one(filter(species, outcome == o), o)),
            one(species, "all")) |>
  mutate(across(where(is.double), ~ round(.x, 2)))

write_csv(outcomes, file.path(out_dir, "outcomes.csv"))
print(outcomes)
