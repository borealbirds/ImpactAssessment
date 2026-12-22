# ---
# title: results tables: species that set the sign of a result on their own
# author: Mannfred Boehm
# created: 2026-12-15
# ---
#
# leave-one-out over the results the other scripts report: the net over all sectors, and each
# sector's net, direct and vegetation parts, for all species, each habitat group (14D) and each
# forest age class (03). a cell sums its species' change in birds (-2 x 14B's shapley_mean; the
# all-sector net from 14C's species change, whose sd carries the sectors' covariance). top: the
# largest contributor in the direction of the cell's sum. k_flip: species removed, largest first,
# before the sum changes sign (1 = pine siskin's case, very old x mines). 95% intervals as 04:
# +-1.96 x sqrt(sum of species' sd^2); none for the all-sector parts (no sd of a species' summed
# part). against_majority: the sum's sign differs from most species'.
# ranks: each class's sectors ordered by net per km2 of footprint and by the vegetation part per
# km2 of direct footprint (04's areas); rank_shift is the largest move of any sector when a
# species is left out.
# -> outputs/influence_cells.csv: one row per grouping x class x sector x part
# -> outputs/influence_species.csv: per species, the significant cells it reverses or erases
#    alone, and its largest rank shift
# run from the RProject root, after 03 and 04.

source(file.path("Rscripts", "misc", "results", "00_species.R"))

area <-
  read_csv(file.path(out_dir, "sector_intensity.csv"), show_col_types = FALSE) |>
  select(sector, shapley_km2, direct_shapley_km2)

sp <-
  species |>
  select(species, common_name, group, change, change_sd) |>
  left_join(read_csv(file.path(out_dir, "species_age_class.csv"), show_col_types = FALSE) |>
              select(species, age_class), by = "species") |>
  mutate(age_class = if_else(group == "non-forest", "non-forest", age_class))

# species in each class
classes <- bind_rows(
  sp |> transmute(species, grouping = "all", cls = "all"),
  sp |> transmute(species, grouping = "habitat", cls = group),
  sp |> filter(group != "non-forest") |> transmute(species, grouping = "age", cls = age_class))


# -----------------------
# birds per species x sector x part

part <- function(p, m, s) transmute(nat, species, sector, part = p, b = -2 * .data[[m]], sd = 2 * .data[[s]])

long <- bind_rows(
  part("net", "shapley_mean", "shapley_sd"),
  part("direct", "shapley_direct_mean", "shapley_direct_sd"),
  part("vegetation", "shapley_vegetation_mean", "shapley_vegetation_sd"))

chk <- long |> filter(part == "net") |> group_by(species) |> summarise(b = sum(b)) |> left_join(sp, by = "species")
stopifnot(all(abs(chk$b - chk$change) < 10))

long <- bind_rows(
  long,
  transmute(sp, species, sector = "all", part = "net", b = change, sd = change_sd),
  long |>
    filter(part != "net") |>
    group_by(species, part) |>
    summarise(sector = "all", b = sum(b), sd = NA_real_, .groups = "drop"))

x <- inner_join(classes, long, by = "species", relationship = "many-to-many")


# -----------------------
# leave one out per cell

cell <- function(d) {
  a  <- sum(d$b)
  se <- sqrt(sum(d$sd^2))
  s  <- sign(a)
  o  <- order(-s * d$b)
  i  <- o[1]
  loo_se <- sqrt(se^2 - d$sd[i]^2)
  tibble(n_species = nrow(d), n_neg = sum(d$b < 0), n_pos = sum(d$b > 0),
         total = a, lo95 = a - 1.96 * se, hi95 = a + 1.96 * se,
         top = d$species[i], top_b = d$b[i], top_share = d$b[i] / a,
         loo = a - d$b[i], loo_lo95 = loo - 1.96 * loo_se, loo_hi95 = loo + 1.96 * loo_se,
         k_flip = which(sign(a - cumsum(d$b[o])) == -s)[1])
}

cells <-
  x |>
  group_by(grouping, cls, sector, part) |>
  group_modify(~ cell(.x)) |>
  ungroup() |>
  left_join(area, by = "sector") |>
  mutate(km2              = if_else(part == "vegetation", direct_shapley_km2, shapley_km2),
         per_km2          = total / km2,
         loo_per_km2      = loo / km2,
         sig              = lo95 > 0 | hi95 < 0,
         loo_sig          = loo_lo95 > 0 | loo_hi95 < 0,
         against_majority = n_pos != n_neg & sign(total) != sign(n_pos - n_neg),
         verdict = case_when(
           k_flip == 1 & sig & loo_sig ~ "reversed by one species",
           sig & !loo_sig              ~ "made n.s. by leaving one out",
           k_flip == 1                 ~ "sign set by one species (sum n.s.)",
           top_share > 0.5             ~ "over half from one species",
           TRUE                        ~ ""))


# -----------------------
# sector ranks per km2, each species left out

v <-
  x |>
  filter(sector != "all", part %in% c("net", "vegetation")) |>
  left_join(area, by = "sector") |>
  mutate(v = b / if_else(part == "vegetation", direct_shapley_km2, shapley_km2))

base <- v |> group_by(grouping, cls, part, sector) |> summarise(base = sum(v), .groups = "drop")

ranks <-
  v |>
  select(grouping, cls, part, sector, species, v) |>
  left_join(base, by = c("grouping", "cls", "part", "sector")) |>
  group_by(grouping, cls, part, species) |>
  summarise(rank_shift = max(abs(rank(base) - rank(base - v))),
            first_was  = sector[which.min(base)],
            first_loo  = sector[which.min(base - v)],
            .groups = "drop")


# -----------------------
# write

flips <-
  cells |>
  filter(verdict %in% c("reversed by one species", "made n.s. by leaving one out")) |>
  group_by(species = top) |>
  summarise(n_reversed = sum(verdict == "reversed by one species"),
            n_erased   = sum(verdict == "made n.s. by leaving one out"),
            cells      = paste(cls, sector, part, sep = ":", collapse = "; "))

moves <-
  ranks |>
  group_by(species) |>
  summarise(rank_shift  = max(rank_shift),
            first_moved = paste(paste0(cls, ":", part, " ", first_was, "->", first_loo)[first_was != first_loo], collapse = "; "))

influence_species <-
  sp |>
  select(species, common_name, group, age_class) |>
  left_join(flips, by = "species") |>
  left_join(moves, by = "species") |>
  mutate(across(c(n_reversed, n_erased), ~ replace_na(.x, 0L))) |>
  arrange(desc(n_reversed + n_erased), desc(rank_shift))

cells |>
  select(grouping, cls, sector, part, verdict, n_species, n_neg, n_pos, against_majority, total:hi95,
         per_km2, top, top_b, top_share, loo:loo_hi95, loo_per_km2, k_flip) |>
  mutate(across(where(is.double), ~ signif(.x, 4))) |>
  write_csv(file.path(out_dir, "influence_cells.csv"))
write_csv(influence_species, file.path(out_dir, "influence_species.csv"))

cells |>
  filter(verdict %in% c("reversed by one species", "made n.s. by leaving one out")) |>
  transmute(grouping, cls, sector, part, verdict, n = n_species, n_neg, n_pos, maj = against_majority,
            total_M = round(total / 1e6, 2), per_km2 = round(per_km2, 2), top,
            share = round(top_share, 2), loo_per_km2 = round(loo_per_km2, 2)) |>
  print(n = Inf, width = Inf)
influence_species |> filter(n_reversed + n_erased > 0 | rank_shift >= 2) |> print(n = Inf, width = Inf)
