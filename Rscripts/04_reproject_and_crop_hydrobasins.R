# ---
# title: Impact Assessment: crop HydroBASINS (Level 5) to study area (Canada)
# author: Mannfred Boehm
# created: August 19, 2025
# ---

# Pfafstetter levels run from 1 (continents) to 12; each Level 5 basin splits into up to 9 at
# Level 6. inputs: the standard (no lakes) North America and Arctic tiles from hydrosheds.org,
# hybas_{na,ar}_lev01-12_v1c.zip, unzipped into data/raw_data/hydrobasins/
#   -> data/raw_data/hydrobasins_masked.gpkg (05's input)

library(terra)

root  <- "G:/Shared drives/BAM_NationalModels5"
level <- 5

# the V5 1 km grid's land: 03's footprint layer, on that grid and masked by a V5 SCANFI layer.
# a basin it misses has no footprint data, so no pixel 07 could train on or backfill
bam_template <- terra::rast(file.path("data", "raw_data", "hirshpearson", "CanHF_1km_masked.tif"))

bam_boundary <-
  terra::vect(file.path(root, "Regions", "BAM_BCR_NationalModel_UnBuffered.shp")) |>
  terra::aggregate()

hybas <- function(region) terra::vect(sprintf("data/raw_data/hydrobasins/hybas_%s_lev01-12_v1c/hybas_%s_lev%02d_v1c.shp", region, region, level))
basins_na <- hybas("na")
basins_ar <- hybas("ar")

basins <-
  rbind(basins_na, basins_ar) |>
  terra::project(bam_boundary) |>
  terra::crop(bam_boundary)

# keep subbasins whose cell centres include at least one non-NA template cell
keep <- terra::extract(!is.na(bam_template), basins, fun = function(x) any(x), touches = FALSE)[, 2]

basins_subset <- basins[which(keep)]

terra::writeVector(basins_subset, file.path("data", "raw_data", "hydrobasins_masked.gpkg"), overwrite = TRUE)
