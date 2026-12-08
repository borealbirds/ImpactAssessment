# ---
# title: fetch density estimates from 32-layer prediction surfaces
# author: Mannfred Boehm + claude opus5.5 
# created: November 18, 2026
# ---
#
#
# this script fetches V5's 32 bootstrap layers for a given species × BCR, 
# and outputs a df with every row being a bootstrap and columns for 
# `species`, `bcr`, `boot`, and weighted population `sum`
#
# these dfs are later aggregated into a single CSV where
# a separate script checks whether the mean density estimate (32 boots) of the re-aligned (offset) 
# bird abundances fall within the 95% CI of the 32 boot V5 estimates 
#
# technically, it'd be better to test the other way around, but 
# both tests come down to roughly "is |shift| smaller than the CI's half-width?"
#


# -----------------------------------------------------------
suppressPackageStartupMessages(library(terra))

year <- 2020
prod_dir <- "/home/mannfred/scratch/impact_assessment"
pred_dir <- file.path(prod_dir, "data/derived_data/predictions")
out_dir <- file.path(prod_dir, "offset_test/ci_check")

# -----------------------------------------------------------
# run one task (from the array) per species, in the order of species_113.txt
species_vec <- scan(file.path(prod_dir, "Rscripts/misc/v5_upstream/species_priority55.txt"), what = "", comment.char = "#", quiet = TRUE)
k <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1")) # fallback value = 1
species <- species_vec[k]
if (is.na(species)) stop("array task ", k, " has no species (", length(species_vec), " in the list)")

# put terra's 32-layer temp files on the node's local disk
terra::terraOptions(tempdir = Sys.getenv("SLURM_TMPDIR", unset = tempdir()))

# for species k, get every BCR folder with a 2020 prediction
bcr_vec <- list.dirs(file.path(pred_dir, species), full.names = FALSE, recursive = FALSE)
bcr_vec <- bcr_vec[file.exists(file.path(pred_dir, species, bcr_vec, year, "observed_bootstraps.tif"))]
message(Sys.time(), " | ", species, ": ", length(bcr_vec), " BCRs (", paste(bcr_vec, collapse = ", "), ")")


# -----------------------------------------------------------
# count birds per bootstrap in one BCR: density (birds/ha) x 100 per 1 km2 cell, weighted by weight.tif

boot_birds <- function(bcr) {
  f_boot   <- file.path(pred_dir, species, bcr, year, "observed_bootstraps.tif")
  f_weight <- file.path(pred_dir, species, bcr, year, "weight.tif")
  if (!file.exists(f_weight)) stop(f_weight, " is missing: run 12C for ", species)
  boots  <- terra::rast(f_boot)
  weight <- terra::rast(f_weight)
  if (terra::nlyr(boots) != 32) stop(f_boot, " has ", terra::nlyr(boots), " layers, not 32")
  if (names(weight)[1] != "weight_v3_touches") stop(f_weight, " is stale: rebuild it with 12C")
  # as 12F reads it
  if (!terra::compareGeom(boots, weight, stopOnError = FALSE)) weight <- terra::resample(weight, boots, method = "near")
  sums <- terra::global(boots * weight, "sum", na.rm = TRUE)[, 1] * 100
  data.frame(species = species, bcr = bcr, boot = seq_along(sums), birds = sums)
}

boots_df <- do.call(rbind, lapply(bcr_vec, boot_birds))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(boots_df, file.path(out_dir, paste0("observed_", species, ".csv")), row.names = FALSE)
message(Sys.time(), " | wrote ", nrow(boots_df), " rows")