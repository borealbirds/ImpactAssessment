# ---
# title: results tables: each species' and class's response to each sector, by bcr
# author: Mannfred Boehm
# created: 2026-12-16
# ---
#
# birds per km2 of each sector's footprint within each bcr (04's bcr_sector_area.csv, shapley km2)
# for each species, habitat group (14D) and forest age class (03): net, direct and vegetation parts
# (OL #9), and the vegetation part per km2 of direct footprint. birds = -2 x 14B's bcr shapley_mean
# (obs - cf, negative = lost). 95% intervals +-1.96 sd; a class's sd = sqrt(sum of species' sd^2)
# (species independent). a cell is eligible when the bcr holds >= 5% of the species' (class's)
# canadian birds and the sector >= 50 km2 there; the vegetation part per direct km2 needs >= 100
# km2 of direct footprint. per km2 values mix response with density (a bcr with more birds has
# more to lose), so compare signs and ranks across bcrs, not sizes.
# loss_rank: sectors of one species (class) x bcr ordered by net per km2, eligible cells only;
# top_clear: the first is below the second by more than 1.96 x sqrt(se1^2 + se2^2) (no covariance).
# flip: a species (class) x sector x part with a significant loss in one eligible bcr and a
# significant gain in another.
# -> outputs/bcr_cells.csv: one row per species or class x bcr x sector
# -> outputs/bcr_flips.csv: one row per species or class x sector x part: eligible bcrs, those with
#    a loss and with a gain, the lowest and highest per km2
# run from the RProject root, after 03 and 04.

source(file.path("Rscripts", "misc", "results", "00_species.R"))

min_share  <- 0.05
min_km2    <- 50
min_direct <- 100

area <- read_csv(file.path(out_dir, "bcr_sector_area.csv"), show_col_types = FALSE)

sp <-
  species |>
  select(species, common_name, group) |>
  left_join(read_csv(file.path(out_dir, "species_age_class.csv"), show_col_types = FALSE) |>
              select(species, age_class), by = "species")

units <- bind_rows(
  sp |> transmute(species, grouping = "species", unit = species),
  sp |> transmute(species, grouping = "habitat", unit = group),
  sp |> filter(group != "non-forest") |> transmute(species, grouping = "age", unit = age_class))
stopifnot(!anyNA(units$unit))


# -----------------------
# birds per species x bcr x sector

b <-
  read_csv(file.path(se_dir, "shapley_bcr.csv"), show_col_types = FALSE) |>
  filter(species %in% sp113) |>
  transmute(species, bcr, sector,
            obs           = 2 * obs_population,
            net           = -2 * shapley_mean,
            net_sd        = 2 * shapley_sd,
            direct        = -2 * shapley_direct_mean,
            direct_sd     = 2 * shapley_direct_sd,
            vegetation    = -2 * shapley_vegetation_mean,
            vegetation_sd = 2 * shapley_vegetation_sd)
stopifnot(n_distinct(b$species) == 113, all(abs(b$direct + b$vegetation - b$net) < 1),
          all(b$bcr %in% area$bcr))


# -----------------------
# species and classes x bcr x sector, per km2

# per km2 of the bcr's shapley footprint, its 95% interval and sign
per <- function(d, p) {
  m <- d[[p]]; s <- d[[paste0(p, "_sd")]]; a <- if_else(d$shapley_km2 > 0, d$shapley_km2, NA)
  tibble(m / a, (m - 1.96 * s) / a, (m + 1.96 * s) / a,
         case_when(m + 1.96 * s < 0 ~ "loss", m - 1.96 * s > 0 ~ "gain", TRUE ~ "ns"),
         .name_repair = ~ paste0(p, c("_km2", "_lo95", "_hi95", "_sign")))
}

cells <-
  units |>
  inner_join(b, by = "species", relationship = "many-to-many") |>
  group_by(grouping, unit, bcr, sector) |>
  summarise(n_species = n(), obs = sum(obs), across(c(net, direct, vegetation), sum),
            across(ends_with("_sd"), ~ sqrt(sum(.x^2))), .groups = "drop") |>
  group_by(grouping, unit, sector) |>
  mutate(bcr_share = obs / sum(obs)) |>
  ungroup() |>
  left_join(area, by = c("bcr", "sector")) |>
  mutate(eligible = bcr_share >= min_share & shapley_km2 >= min_km2)

cells <-
  bind_cols(cells, per(cells, "net"), per(cells, "direct"), per(cells, "vegetation")) |>
  mutate(ad                  = if_else(direct_shapley_km2 >= min_direct, direct_shapley_km2, NA),
         vegetation_dir      = vegetation / ad,
         vegetation_dir_lo95 = (vegetation - 1.96 * vegetation_sd) / ad,
         vegetation_dir_hi95 = (vegetation + 1.96 * vegetation_sd) / ad) |>
  select(-ad)

# sectors ranked by net per km2 within each species (class) x bcr
ranks <-
  cells |>
  filter(eligible) |>
  mutate(se = net_sd / shapley_km2) |>
  group_by(grouping, unit, bcr) |>
  arrange(net_km2, .by_group = TRUE) |>
  mutate(loss_rank = row_number(),
         top_clear = if_else(loss_rank == 1, n() == 1 | lead(net_km2) - net_km2 > 1.96 * sqrt(se^2 + lead(se)^2), NA)) |>
  ungroup() |>
  select(grouping, unit, bcr, sector, loss_rank, top_clear)

cells <-
  cells |>
  left_join(ranks, by = c("grouping", "unit", "bcr", "sector")) |>
  left_join(select(sp, unit = species, common_name, group), by = "unit") |>
  relocate(common_name, group, .after = unit) |>
  arrange(factor(grouping, c("habitat", "age", "species")), unit, bcr, sector)


# -----------------------
# flips across bcrs

flip <- function(p) {
  cells |>
    filter(eligible) |>
    rename(km2 = all_of(paste0(p, "_km2")), sign = all_of(paste0(p, "_sign"))) |>
    group_by(grouping, unit, common_name, group, sector) |>
    summarise(part      = p,
              n_bcr     = n(),
              loss_bcrs = paste(bcr[sign == "loss"], collapse = " "),
              gain_bcrs = paste(bcr[sign == "gain"], collapse = " "),
              low_bcr   = bcr[which.min(km2)],
              low_km2   = min(km2),
              high_bcr  = bcr[which.max(km2)],
              high_km2  = max(km2),
              .groups   = "drop") |>
    mutate(flip = loss_bcrs != "" & gain_bcrs != "")
}

flips <-
  bind_rows(flip("net"), flip("direct"), flip("vegetation")) |>
  filter(n_bcr >= 2) |>
  arrange(factor(grouping, c("habitat", "age", "species")), unit, sector, factor(part, c("net", "direct", "vegetation")))


# -----------------------
# write

write_csv(mutate(cells, across(where(is.double), ~ signif(.x, 4))), file.path(out_dir, "bcr_cells.csv"), na = "")
write_csv(mutate(flips, across(where(is.double), ~ signif(.x, 4))), file.path(out_dir, "bcr_flips.csv"), na = "")

flips |>
  group_by(grouping, part) |>
  summarise(pairs = n(), flips = sum(flip), .groups = "drop") |>
  print()
flips |>
  filter(grouping != "species", flip) |>
  select(unit, sector, part, loss_bcrs, gain_bcrs, low_km2, high_km2) |>
  print(n = Inf, width = Inf)
