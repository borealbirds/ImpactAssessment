# ---
# title: results tables: change by sector, in birds and per km2 of footprint
# author: Mannfred Boehm
# created: 2026-12-14
# ---
#
# birds = obs - cf over the 113 reported species (-2 x 14B's shapley_mean, which is cf - obs in
# males). a sector's loss / gain sums the species whose change from that sector is negative /
# positive (gross: shares are of the sum over all sectors). 95% intervals: +-1.96 se,
# se = 2 x sqrt(sum of species' sd^2) (species independent). direct and vegetation parts: OL #9.
# footprint = sector > 0 and CanHF >= 1, inside the subbasins. per km2, the area is land only
# (off V5's water mask, inside its data limit, both touches = TRUE as in 12C: birds are 0 on
# water), each cell's km2 split equally among the sectors covering it: the shapley value of area,
# which sums to the union, as shapley splits the birds in shared cells. the vegetation part acts
# only on direct footprint (OL #10, 12F's sec_direct) and is split equally among the sectors whose
# direct footprint covers a cell, so it is also given per shapley km2 of direct land: the land
# each sector converts (mines and oil and gas: point discs, 5-8% of their footprint).
# -> outputs/sectors.csv: areas and M birds per sector, and all sectors
# -> outputs/sector_intensity.csv: birds per shapley km2 (vegetation_dir: the vegetation part per
#    shapley km2 of direct land; _own: per km2 of the sector's own land footprint)
# -> outputs/bcr_sector_area.csv: the same shapley km2 within each canadian bcr (cells touching
#    its unbuffered polygon, touches = TRUE as 12C: a boundary cell counts in both bcrs, as its
#    birds do; the bcrs sum to ~1% over the national areas)
# run from the RProject root, ~7 min.

library(terra)
library(tidyverse)
terraOptions(todisk = TRUE)   # 16 sector layers in memory bad_alloc on the laptop

subbasins <- file.path("data", "raw_data", "hydrobasins_lev06_masked_merged_subset.gpkg")   # c2d's; level 5 for v5.1
hd        <- file.path("data", "raw_data", "hirshpearson")
out_dir   <- file.path("Rscripts", "misc", "results", "outputs")
sectors   <- c("crop", "pasture", "built", "roads", "rail", "oil_gas", "mines", "dam_and_associated_reservoir")

sp <- readLines(file.path("Rscripts", "species_113.txt"))
sp <- sp[!grepl("^#", sp) & nzchar(sp)]

n <-
  read_csv(file.path("data", "derived_data", "sector_effects", "shapley_national.csv"), show_col_types = FALSE) |>
  filter(species %in% sp) |>
  mutate(b = -2 * shapley_mean)
stopifnot(n_distinct(n$species) == 113, setequal(n$sector, sectors))


# -----------------------
# footprint areas

hf     <- rast(file.path(hd, "CanHF_1km_morethan1.tif"))
inside <- rasterize(project(vect(subbasins), hf), hf, field = 1, background = 0)
base   <- inside * ifel(is.na(hf), 0, hf >= 1)

ext_poly <- as.polygons(ext(hf), crs = crs(hf))
to_grid  <- function(f) { v <- vect(f); project(crop(v, project(ext_poly, crs(v))), crs(hf)) }
water    <- rasterize(to_grid("data/raw_data/v5_gis/WaterMask_Canada.shp"), hf, field = 1, background = 0, touches = TRUE)
inlim    <- rasterize(to_grid("data/raw_data/v5_gis/DataLimitationsMask.shp"), hf, field = 1, background = 0, touches = TRUE)
land     <- base * (1 - water) * inlim

fp <- rast(lapply(sectors, function(s) { r <- rast(file.path(hd, paste0(s, ".tif"))); ifel(is.na(r), 0, r > 0) }))
dr <- rast(lapply(sectors, function(s) { r <- rast(file.path(hd, paste0(s, "_direct.tif"))); ifel(is.na(r), 0, r == 1) }))

fp_base <- fp * base
fp_land <- fp * land
k       <- sum(fp_land)   # sectors present in each cell
share   <- ifel(k > 0, fp_land / k, 0)
dl      <- dr * fp_land   # direct land
kd      <- sum(dl)        # sectors with direct footprint in each cell
dshare  <- ifel(kd > 0, dl / kd, 0)
names(fp_base) <- names(dr) <- names(fp_land) <- names(share) <- names(dl) <- names(dshare) <- sectors   # ifel drops layer names

km2  <- function(r) global(r, "sum", na.rm = TRUE)[[1]]
area <- tibble(sector             = sectors,
               footprint_km2      = sapply(sectors, function(s) km2(fp_base[[s]])),
               land_km2           = sapply(sectors, function(s) km2(fp_land[[s]])),
               shapley_km2        = sapply(sectors, function(s) km2(share[[s]])),
               direct_land_km2    = sapply(sectors, function(s) km2(dl[[s]])),
               direct_shapley_km2 = sapply(sectors, function(s) km2(dshare[[s]])))
union_km2        <- km2(sum(fp_base) > 0)
union_land_km2   <- km2(k > 0)
union_direct_km2 <- km2(kd > 0)
stopifnot(abs(union_land_km2 - sum(area$shapley_km2)) < 1, abs(union_direct_km2 - sum(area$direct_shapley_km2)) < 1)

# by bcr: footprint cells' shares, summed over the cells each bcr touches
idx <- which(values(k, mat = FALSE) > 0)
v   <- as.matrix(cbind(terra::extract(share, idx), terra::extract(dshare, idx)))
colnames(v) <- c(paste0(sectors, "|shapley_km2"), paste0(sectors, "|direct_shapley_km2"))
bcr <- vect(file.path("data", "raw_data", "Regions", "BAM_BCR_NationalModel_Unbuffered.shp"))
bcr <- project(bcr[bcr$country == "can", ], crs(hf))
bcr_area <-
  map_dfr(seq_len(nrow(bcr)), function(i) {
    s <- colSums(v[idx %in% cells(hf, bcr[i], touches = TRUE)[, "cell"], , drop = FALSE])
    tibble(bcr = paste0("can", bcr$subUnit[i]), key = names(s), km2 = s)
  }) |>
  separate(key, c("sector", "what"), sep = "\\|") |>
  pivot_wider(names_from = what, values_from = km2)
r <- bcr_area |> group_by(sector) |> summarise(km2 = sum(shapley_km2)) |> left_join(area, by = "sector")
stopifnot(all(r$km2 / r$shapley_km2 > 1, r$km2 / r$shapley_km2 < 1.03))


# -----------------------
# birds per sector

# sum of birds over species x sectors and its 95% interval, from 14B's sd in males
ci <- function(b, sd, nm) {
  m  <- sum(b)
  se <- 2 * sqrt(sum(sd^2))
  setNames(tibble(m, m - 1.96 * se, m + 1.96 * se), paste0(nm, c("", "_lo95", "_hi95")))
}

birds <-
  n |>
  group_by(sector) |>
  group_modify(~ bind_cols(
    tibble(n_loss_sp = sum(.x$b < 0), n_gain_sp = sum(.x$b > 0)),
    ci(.x$b[.x$b < 0], .x$shapley_sd[.x$b < 0], "loss"),
    ci(.x$b[.x$b > 0], .x$shapley_sd[.x$b > 0], "gain"),
    ci(.x$b, .x$shapley_sd, "net"),
    ci(-2 * .x$shapley_direct_mean, .x$shapley_direct_sd, "direct"),
    ci(-2 * .x$shapley_vegetation_mean, .x$shapley_vegetation_sd, "vegetation"))) |>
  ungroup()

# all sectors: net from each species' total impact (one species' sectors are not independent)
tsd <- distinct(n, species, total_HF_impact_sd)$total_HF_impact_sd
stopifnot(length(tsd) == 113)
all <- bind_cols(tibble(sector = "all", footprint_km2 = union_km2, land_km2 = union_land_km2,
                        shapley_km2 = union_land_km2, direct_land_km2 = union_direct_km2,
                        direct_shapley_km2 = union_direct_km2, loss = sum(birds$loss), gain = sum(birds$gain)),
                 ci(n$b, tsd, "net"),
                 tibble(direct = sum(birds$direct), vegetation = sum(birds$vegetation)))

d <- bind_rows(left_join(area, birds, by = "sector") |> arrange(net), all)


# -----------------------
# write

sectors_out <-
  d |>
  mutate(footprint_share_pct = 100 * footprint_km2 / union_km2,
         loss_share_pct      = 100 * loss / all$loss,
         gain_share_pct      = 100 * gain / all$gain,
         across(loss:vegetation_hi95, ~ .x / 1e6)) |>
  select(sector, footprint_km2, footprint_share_pct, land_km2, direct_land_km2, direct_shapley_km2, n_loss_sp, n_gain_sp,
         loss:loss_hi95, loss_share_pct, gain:gain_hi95, gain_share_pct, net:vegetation_hi95) |>
  rename_with(~ paste0(.x, "_M"), loss:vegetation_hi95 & !ends_with("pct")) |>
  mutate(across(where(is.double), ~ round(.x, 2)))
write_csv(sectors_out, file.path(out_dir, "sectors.csv"), na = "")

intensity <-
  d |>
  mutate(loss_own = loss / land_km2, gain_own = gain / land_km2, net_own = net / land_km2,
         vegetation_dir      = vegetation / direct_shapley_km2,
         vegetation_dir_lo95 = vegetation_lo95 / direct_shapley_km2,
         vegetation_dir_hi95 = vegetation_hi95 / direct_shapley_km2,
         across(loss:vegetation_hi95, ~ .x / shapley_km2)) |>
  select(sector, shapley_km2, direct_shapley_km2, land_km2, n_loss_sp, n_gain_sp, loss:net_hi95, direct, vegetation,
         vegetation_dir, vegetation_dir_lo95, vegetation_dir_hi95, loss_own, gain_own, net_own) |>
  arrange(sector == "all", loss) |>
  mutate(across(where(is.double), ~ round(.x, 1)))
write_csv(intensity, file.path(out_dir, "sector_intensity.csv"), na = "")
write_csv(mutate(bcr_area, across(where(is.double), ~ round(.x, 1))), file.path(out_dir, "bcr_sector_area.csv"))

print(sectors_out, width = Inf)
print(intensity, width = Inf)
