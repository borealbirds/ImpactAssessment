# ---
# title: VATH zero-footprint surveys, locality controls
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# does the deficit shrink because matches are nearby, or because the Z surveys that have a nearby
# match are a different subset? each distance- or project-limited match is paired with the same Z
# rows matched without the limit. also the road surplus within D, locally, and Z by region.
# -> outputs/VATH_zero_footprint_{locality,by_region}.csv
# run from the RProject root, after vath_cache.R:
# Rscript Rscripts/misc/vath_investigation/zero_footprint_surveys/vath_local.R

source(file.path("Rscripts", "misc", "vath_investigation", "zero_footprint_surveys", "vath_setup.R"))


# -----------------------
# Z: limited vs the same rows unlimited

md_all <- match_set(iZ, iD)
pair <- function(md_c, lab) {
  ok <- !is.na(md_c[, 1])
  rbind(ratio_ci(iZ[ok], md_c[ok, , drop = FALSE], paste0(lab, ": limited")),
        ratio_ci(iZ[ok], md_all[ok, , drop = FALSE], paste0(lab, ": same rows, unlimited")))
}
R <- do.call(rbind, c(lapply(c(5, 10, 25, 50, 100), function(r) pair(match_set(iZ, iD, rad_km = r), sprintf("Within %d km", r))),
                      list(pair(match_set(iZ, iD, same = tr$project), "Same project"))))


# -----------------------
# within D: a road at the cell vs none, locally

set.seed(4)
dr   <- sample(iD[road[iD]], 2000)
md_r <- match_set(dr, iD[!road[iD]])
W <- list(ratio_ci(dr, md_r, "Within D, road / no road: unlimited"))
for (r in c(10, 25)) {
  md_l <- match_set(dr, iD[!road[iD]], rad_km = r)
  ok   <- !is.na(md_l[, 1])
  W <- c(W, list(ratio_ci(dr[ok], md_l[ok, , drop = FALSE], sprintf("Within D, road / no road, within %d km: limited", r)),
                 ratio_ci(dr[ok], md_r[ok, , drop = FALSE], sprintf("Within D, road / no road, within %d km: same rows, unlimited", r))))
}
R <- rbind(R, do.call(rbind, W))
print(R, row.names = FALSE)
write.csv(R, file.path(out_dir, "VATH_zero_footprint_locality.csv"), row.names = FALSE)


# -----------------------
# where the Z surveys are

bc   <- vect(file.path(inv_dir, "data", "bc_boundary.gpkg"))
inbc <- !is.na(terra::extract(bc[, 1], project(vect(data.frame(lon = tr$lon, lat = tr$lat), geom = c("lon", "lat"), crs = "EPSG:4326"), crs(bc)))[, 2])
reg  <- ifelse(inbc, "BC", ifelse(tr$lat <= 49, "USA", "Alberta and other Canada"))
tabR <- do.call(rbind, lapply(sort(unique(reg)), function(g) {
  data.frame(region = g, Z = sum(Z & reg == g), D = sum(!Z & reg == g), Z_share = round(100 * mean(Z[reg == g]), 2),
             dens_Z = round(100 * mean(dens[Z & reg == g]), 2), dens_D = round(100 * mean(dens[!Z & reg == g]), 2))
}))
print(tabR, row.names = FALSE) # dens in birds/km2, unmatched
write.csv(tabR, file.path(out_dir, "VATH_zero_footprint_by_region.csv"), row.names = FALSE)

tp <- sort(table(tr$project[Z]), decreasing = TRUE)[1:8]
print(data.frame(project = names(tp), Z = as.vector(tp), pct_of_project = round(100 * as.vector(tp) / as.vector(table(tr$project)[names(tp)]), 1)), row.names = FALSE)
