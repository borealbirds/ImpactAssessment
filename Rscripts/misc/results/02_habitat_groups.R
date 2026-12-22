# ---
# title: results tables: losses and gains by habitat group
# author: Mannfred Boehm
# created: 2026-12-14
# ---
#
# habitat groups from 14D (Anna's canopy cover and conifer proportion classes).
# -> outputs/habitat_groups.csv (columns: 00_species.R's group_table())
# run from the RProject root.

source(file.path("Rscripts", "misc", "results", "00_species.R"))

groups <- c("conifer", "deciduous", "mixedwood", "forest no type", "non-forest")
stopifnot(setequal(species$group, groups))

habitat <- group_table(species, "group", groups)
write_csv(habitat, file.path(out_dir, "habitat_groups.csv"))
print(select(habitat, group:n_no_change, loss_M, loss_share_pct, gain_M, gain_share_pct))
