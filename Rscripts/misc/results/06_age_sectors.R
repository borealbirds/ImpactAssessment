# ---
# title: results tables: losses and gains per km2 of footprint, by forest age class x sector
# author: Mannfred Boehm
# created: 2026-12-15
# ---
#
# 04's sector intensity split by 03's age classes. within a class, a sector's loss / gain sums the
# class's species whose change from that sector is negative / positive (as 04, so the classes sum
# to 04's sector totals). birds = -2 x 14B's shapley_mean (obs - cf). per km2 = per shapley km2
# of land footprint (04): roads' extent is divided out. vegetation_dir: the vegetation part per
# shapley km2 of direct land (04), the land each sector converts; the fair footing for point-mapped
# mines and oil and gas, whose footprint is 92-95% influence zone. 95% intervals: +-1.96 se,
# se = 2 x sqrt(sum of species' sd^2) (species independent), divided by the area.
# _nopisi: net, direct and vegetation_dir without pine siskin (very old), whose direct part is
# most of mines' and roads' for that class.
# -> outputs/age_sectors.csv: birds per km2; loss_rank and veg_dir_rank within each class
#    (1 = most lost)
# run from the RProject root, after 03 and 04.

source(file.path("Rscripts", "misc", "results", "00_species.R"))

ages <- c("young", "mature", "old", "v-old/old", "very old", "forest no age class", "non-forest")

area <-
  read_csv(file.path(out_dir, "sector_intensity.csv"), show_col_types = FALSE) |>
  filter(sector != "all") |>
  select(sector, shapley_km2, direct_shapley_km2, loss_04 = loss, gain_04 = gain)

cls <-
  species |>
  select(species, group) |>
  left_join(read_csv(file.path(out_dir, "species_age_class.csv"), show_col_types = FALSE) |>
              select(species, age_class), by = "species") |>
  mutate(age_class = if_else(group == "non-forest", "non-forest", age_class))
stopifnot(nrow(cls) == 113, all(cls$age_class %in% ages))


# -----------------------
# birds per class x sector

# sum of birds over species and its 95% interval, from 14B's sd in males
ci <- function(b, sd, nm) {
  m  <- sum(b)
  se <- 2 * sqrt(sum(sd^2))
  setNames(tibble(m, m - 1.96 * se, m + 1.96 * se), paste0(nm, c("", "_lo95", "_hi95")))
}

per_km2 <- function(x)
  x |>
  group_by(age_class, sector) |>
  group_modify(~ bind_cols(
    tibble(n_species = nrow(.x), n_loss_sp = sum(.x$b < 0), n_gain_sp = sum(.x$b > 0)),
    ci(.x$b[.x$b < 0], .x$shapley_sd[.x$b < 0], "loss"),
    ci(.x$b[.x$b > 0], .x$shapley_sd[.x$b > 0], "gain"),
    ci(.x$b, .x$shapley_sd, "net"),
    ci(-2 * .x$shapley_direct_mean, .x$shapley_direct_sd, "direct"),
    ci(-2 * .x$shapley_vegetation_mean, .x$shapley_vegetation_sd, "vegetation"))) |>
  ungroup() |>
  left_join(area, by = "sector") |>
  mutate(vegetation_dir      = vegetation / direct_shapley_km2,
         vegetation_dir_lo95 = vegetation_lo95 / direct_shapley_km2,
         vegetation_dir_hi95 = vegetation_hi95 / direct_shapley_km2,
         across(loss:vegetation_hi95, ~ .x / shapley_km2))

b <- nat |> mutate(b = -2 * shapley_mean) |> inner_join(cls, by = "species")
d <- per_km2(b)

# pine siskin alone carries very old's positive direct part (mines, roads)
nopisi <-
  per_km2(filter(b, species != "PISI")) |>
  select(age_class, sector, net:direct_hi95, vegetation_dir:vegetation_dir_hi95) |>
  rename_with(~ paste0(.x, "_nopisi"), -c(age_class, sector))
d <- left_join(d, nopisi, by = c("age_class", "sector"))

# the classes sum to 04's per-km2 losses and gains
chk <- d |> group_by(sector) |> summarise(loss = sum(loss), gain = sum(gain), loss_04 = loss_04[1], gain_04 = gain_04[1])
stopifnot(all(abs(chk$loss - chk$loss_04) < 0.1), all(abs(chk$gain - chk$gain_04) < 0.1))


# -----------------------
# write

age_sectors <-
  d |>
  group_by(age_class) |>
  mutate(loss_rank = rank(loss), veg_dir_rank = rank(vegetation_dir)) |>
  ungroup() |>
  arrange(match(age_class, ages), loss_rank) |>
  select(age_class, sector, loss_rank, veg_dir_rank, n_species, n_loss_sp, n_gain_sp, shapley_km2,
         direct_shapley_km2, loss:vegetation_hi95, vegetation_dir:vegetation_dir_hi95, ends_with("_nopisi")) |>
  mutate(across(where(is.double), ~ round(.x, 2)))
write_csv(age_sectors, file.path(out_dir, "age_sectors.csv"))

for (v in c("loss", "vegetation_dir"))
  age_sectors |>
    select(age_class, sector, all_of(v)) |>
    pivot_wider(names_from = sector, values_from = all_of(v)) |>
    print(width = Inf)
