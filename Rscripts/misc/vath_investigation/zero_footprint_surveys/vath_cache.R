# ---
# title: VATH zero-footprint surveys, inputs
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# V5 bootstrap 1's VATH can10 training rows (V5 06.Bootstrap.R:88-105, verbatim) with each
# survey's own offset (matched by id), the splits of the five footprint covariates, elevation,
# and the 12 Hirsh-Pearson pressures at each survey's 1 km cell.
# -> ../data/zero_footprint/{refit/v5_b1.rds, refit/train_b1.rds, zero_fp_allsplits_VATH_can10.rds,
#    vath_cache_extra.rds}
# run from the RProject root: Rscript Rscripts/misc/vath_investigation/zero_footprint_surveys/vath_cache.R

library(dplyr)
library(gbm)
library(terra)

ia_dir    <- getwd()
nm_root   <- "G:/Shared drives/BAM_NationalModels5"
inv_dir   <- file.path(ia_dir, "Rscripts", "misc", "vath_investigation")
cache_dir <- file.path(inv_dir, "data", "zero_footprint")
dir.create(file.path(cache_dir, "refit"), showWarnings = FALSE, recursive = TRUE)

sp    <- "VATH"
bcr   <- "can10"
fpv   <- c("CanHF_1km", "CanHF_5x5", "CCNL_1km", "canroad_1km", "canroad_5x5")
press <- c("built", "crop", "pasture", "population_density", "night_lights", "roads", "rail", "nav_water",
           "dam_and_associated_reservoir", "mines", "oil_gas", "forestry_harvest")


# -----------------------
# bootstrap 1's model and training rows

m0_f <- file.path(cache_dir, "refit", "v5_b1.rds")
if (!file.exists(m0_f)) {
  e <- new.env()
  load(file.path(nm_root, "output", "06_bootstraps", sp, paste0(sp, "_", bcr, ".Rdata")), envir = e)
  saveRDS(e$b.list[[1]], m0_f)
  rm(e)
}
m0 <- readRDS(m0_f)

tr_f <- file.path(cache_dir, "refit", "train_b1.rds")
if (!file.exists(tr_f)) {
  d <- new.env()
  load(file.path(nm_root, "data", "04_NM5.0_data_stratify.Rdata"), envir = d)
  bcrlist <- d$bcrlist; bootlist <- d$bootlist; bird <- d$bird; cov <- d$cov; visit <- d$visit; offsets <- d$offsets
  rm(d)
  i <- 1L; bcr.i <- bcr; spp.i <- sp
  covsnew.i <- data.frame(var = m0$var.names)
  visit.i <- bcrlist[bcrlist[,bcr.i]>0, c("id", bcr.i)] |>
    dplyr::filter(id %in% bootlist[[i + 2]])
  bird.i <- bird[as.character(visit.i$id), spp.i]
  cov.i <- cov[cov$id %in% visit.i$id, colnames(cov) %in% covsnew.i$var]
  year.i <- visit[visit$id %in% visit.i$id, "year"]
  dat.i <- cbind(bird.i, year.i, cov.i) |>
    rename(count = bird.i)
  off.i <- offsets[offsets$id %in% visit.i$id, spp.i]

  # V5 pairs these objects by position; offsets are not in visit.i's order (PR1)
  ord <- list(cov = cov$id[cov$id %in% visit.i$id], visit = visit$id[visit$id %in% visit.i$id],
              offsets = offsets$id[offsets$id %in% visit.i$id])
  vi  <- visit[match(visit.i$id, visit$id), ]
  saveRDS(list(dat = dat.i, off = off.i, id = visit.i$id, same_order = sapply(ord, identical, visit.i$id),
               off_ids = ord$offsets, off_aligned = offsets[[spp.i]][match(visit.i$id, offsets$id)],
               bcr_code = visit.i[[bcr.i]], source = vi$source, loc = vi$location, project = vi$project,
               year = vi$year, lat = vi$lat, lon = vi$lon), tr_f)
  rm(bcrlist, bootlist, bird, cov, visit, offsets)
}
tr <- readRDS(tr_f)
stopifnot(identical(names(tr$dat)[-1], m0$var.names), all(tr$same_order[c("cov", "visit")]))


# -----------------------
# zero bin: on 0's side of every split of a footprint covariate in bootstrap 1's trees

hs <- lapply(setNames(fpv, fpv), function(v) {
  k <- match(v, m0$var.names) - 1L
  unlist(lapply(m0$trees, function(t) t[[2]][t[[1]] == k]))
})
saveRDS(list(hs), file.path(cache_dir, "zero_fp_allsplits_VATH_can10.rds"))

zero_bin <- function(x, s) !is.na(x) & x >= max(c(-Inf, s[s <= 0])) & x < min(c(Inf, s[s > 0]))
Z  <- zero_bin(tr$dat$CanHF_1km, hs$CanHF_1km) #717
Z5 <- Reduce(`&`, lapply(fpv, function(v) zero_bin(tr$dat[[v]], hs[[v]]))) #72
cat("rows", nrow(tr$dat), "| Z", sum(Z), "| all five at 0", sum(Z5), "\n")


# -----------------------
# elevation and pressures at each survey

pts  <- vect(data.frame(lon = tr$lon, lat = tr$lat), geom = c("lon", "lat"), crs = "EPSG:4326")
dem  <- rast(file.path(inv_dir, "data", "dem_bc_1km.tif"))
elev <- terra::extract(dem, project(pts, crs(dem)))[, 2]

# the four diffuse layers (population, lights, navigable water, forestry) are area means on a
# slightly different grid, so extract at points, never stack
hp  <- file.path(ia_dir, "data", "raw_data", "hirshpearson")
p5  <- project(pts, "EPSG:5072")
PR  <- as.data.frame(sapply(c(press, "CanHF_1km_masked"), function(l) terra::extract(rast(file.path(hp, paste0(l, ".tif"))), p5)[, 2]))
PR[is.na(PR)] <- 0
cat("NA elevation", sum(is.na(elev)), "| cor(V5 CanHF_1km, our area-mean CanHF)",
    round(cor(tr$dat$CanHF_1km, PR$CanHF_1km_masked, use = "complete"), 3), "\n") #0, 0.939
saveRDS(list(Z = Z, Z5 = Z5, hs = hs, elev = elev, PR = PR), file.path(cache_dir, "vath_cache_extra.rds"))
