# ---
# title: results tables: losses and gains by forest age class
# author: Mannfred Boehm
# created: 2026-12-14
# ---
#
# one forest age class per forest species from Anna's ForestAge curves
# (IndicatorSpecies_Drake_etal_CJFR.csv): young < 40 years, mature 40-80, old 80-150, very old
# > 150, v-old/old a preference straddling 150. labelled as 14D labels conifer type: a curve
# counts when S > ln(1.5), each BCR's label votes weighted by the species' observed 2020 birds
# there, local scale first, then landscape; can11 votes with the species' can61 label. a curve
# whose peaks fall in both old and very old is v-old/old. non-forest species (14D) get no class:
# Anna's age availability is forested area only.
# -> outputs/age_classes.csv (columns: 00_species.R's group_table())
# -> outputs/species_age_class.csv: each forest species' class, its vote share and scale
# run from the RProject root.

source(file.path("Rscripts", "misc", "results", "00_species.R"))

ages <- c("young", "mature", "old", "v-old/old", "very old")


# -----------------------
# one class per species

curves <-
  read_csv(file.path("data", "raw_data", "anna_data", "IndicatorSpecies_Drake_etal_CJFR.csv"),
           show_col_types = FALSE, name_repair = "unique_quiet") |>
  filter(Group == "ForestAge", Class != ".", S > log(1.5)) |>
  group_by(species, bcr = BCR, scale = if_else(scale == "200m", "local", "landscape")) |>
  summarise(label = if (n_distinct(Class) == 1) Class[1]
                    else if (all(Class %in% c("old", "very old", "v-old/old"))) "v-old/old"
                    else "mixed", .groups = "drop")
stopifnot(all(curves$label %in% ages))

pop <- read_csv(file.path(se_dir, "results_bcr.csv"), show_col_types = FALSE) |> select(species, bcr, observed)

vote <- function(sc) {
  l <- filter(curves, scale == sc)
  l <- bind_rows(l, filter(l, bcr == "can61") |> mutate(bcr = "can11"))
  inner_join(pop, l, by = c("species", "bcr")) |>
    group_by(species, label) |>
    summarise(w = sum(observed), n_bcr = n(), .groups = "drop_last") |>
    mutate(share = w / sum(w), n_bcr = sum(n_bcr)) |>
    slice_max(w, n = 1, with_ties = FALSE) |>
    ungroup() |>
    transmute(species, age = label, age_share = round(share, 3), age_n_bcr = n_bcr, age_source = sc)
}
local <- vote("local")
age   <- bind_rows(local, filter(vote("landscape"), !species %in% local$species))

species <-
  species |>
  left_join(age, by = "species") |>
  mutate(age_class = case_when(group == "non-forest" ~ "non-forest",
                               is.na(age)            ~ "forest no age class",
                               TRUE                  ~ age))

species |>
  filter(group != "non-forest") |>
  select(species, common_name, group, age_class, age_share, age_n_bcr, age_source) |>
  arrange(match(age_class, c(ages, "forest no age class")), species) |>
  write_csv(file.path(out_dir, "species_age_class.csv"), na = "")


# -----------------------
# losses and gains by class

age_table <- group_table(species, "age_class", c(ages, "forest no age class", "non-forest"))
write_csv(age_table, file.path(out_dir, "age_classes.csv"))
print(select(age_table, age_class:n_no_change, loss_M, loss_share_pct, gain_M, gain_share_pct, net_M, net_pct))
