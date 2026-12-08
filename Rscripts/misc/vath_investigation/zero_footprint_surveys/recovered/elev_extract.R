# Elevation (../../data/dem_bc_1km.tif: elevatr AWS tiles z7, area-averaged to the mosaic's
# 1 km grid; ../../bc_valley_bottoms/bc_dem.R) at (1) the 57,035 training rows of VATH can10 bootstrap 1,
# from V5's visit coordinates, and (2) the 5,000 can10 footprint pixels, rebuilt with
# refit_bbs.R's set.seed(1) draw and checked against the cached covariates.
suppressPackageStartupMessages(library(terra))
ia  <- "C:/Users/mannf/Drive/boreal_avian_modelling_project/ImpactAssessment"
out <- file.path(ia, "Rscripts/misc/vath_investigation/data/zero_footprint")
tr <- readRDS(file.path(out, "refit/train_b1.rds"))
px <- readRDS(file.path(out, "refit/pixels_can10.rds"))

crd_f <- file.path(out, "train_b1_coords.rds")
if (!file.exists(crd_f)) {
  e <- new.env(); load("G:/Shared drives/BAM_NationalModels5/data/04_NM5.0_data_stratify.Rdata", envir = e)
  vi <- e$visit[match(tr$id, e$visit$id), c("id", "lat", "lon", "location")]
  rm(e); gc(verbose = FALSE)
  stopifnot(identical(vi$id, tr$id))
  saveRDS(vi, crd_f)
}
vi <- readRDS(crd_f)
cat("training rows with coordinates:", sum(!is.na(vi$lat)), "of", nrow(vi), "| locations agree:", mean(vi$location == tr$loc), "\n")

bcr <- "can10"; n_px <- 5000L
sectors <- c("crop", "pasture", "built", "roads", "rail", "oil_gas", "mines", "dam_and_associated_reservoir")
mos  <- rast(file.path(ia, "data/raw_data/covariates_mosaiced/covariates_mosaiced_2020.tif"))
bcrs <- vect(file.path(ia, "data/raw_data/Regions/BAM_BCR_NationalModel_Unbuffered.shp"))
hp   <- file.path(ia, "data/raw_data/hirshpearson")
poly <- bcrs[bcrs$country == "can" & bcrs$subUnit == as.integer(sub("can", "", bcr))]
tmpl <- crop(mos[[1]], poly, snap = "out")
inbcr <- values(rasterize(poly, tmpl, touches = TRUE, background = 0), mat = FALSE) == 1
hf <- values(project(rast(file.path(hp, "CanHF_1km_morethan1.tif")), tmpl, method = "near"), mat = FALSE)
fp <- Reduce(`|`, lapply(sectors, function(s) {
  v <- values(project(rast(file.path(hp, paste0(s, ".tif"))), tmpl, method = "near"), mat = FALSE)
  !is.na(v) & v > 0
}))
cells <- which(fp & !is.na(hf) & hf >= 1 & inbcr)
stopifnot(length(cells) == px$n_fp)
set.seed(1); cells <- sort(sample(cells, n_px))
xy <- xyFromCell(tmpl, cells)
chk <- terra::extract(mos[[c("ERAMAT_1km", "SCANFIprcC_5x5", "mTPI_1km")]], cellFromXY(mos, xy))
stopifnot(isTRUE(all.equal(chk$ERAMAT_1km, px$X_all$ERAMAT_1km)), isTRUE(all.equal(chk$SCANFIprcC_5x5, px$X_all$SCANFIprcC_5x5)))
cat("pixel draw reproduced: covariates match the cache\n")

dem <- rast(file.path(ia, "Rscripts/misc/vath_investigation/data/dem_bc_1km.tif"))
elev_px <- terra::extract(dem, xy)[, 1]
pts <- project(vect(data.frame(lon = vi$lon, lat = vi$lat), geom = c("lon", "lat"), crs = "EPSG:4326"), crs(dem))
elev_tr <- terra::extract(dem, pts)[, 2]
cat("NA elevation: pixels", sum(is.na(elev_px)), "| training rows", sum(is.na(elev_tr)), "\n")
miss <- which(is.na(elev_tr))
if (length(miss)) {
  u <- unique(data.frame(x = vi$lon[miss], y = vi$lat[miss]))
  cat("fetching", nrow(u), "outside-DEM locations from elevatr (AWS z7)\n")
  ep <- elevatr::get_elev_point(u, prj = "EPSG:4326", src = "aws", z = 7)
  key <- paste(u$x, u$y); got <- sf::st_drop_geometry(ep)$elevation
  elev_tr[miss] <- got[match(paste(vi$lon[miss], vi$lat[miss]), key)]
  cat("still NA after elevatr:", sum(is.na(elev_tr)), "\n")
}
cat("elevation (m), median [IQR]: pixels", quantile(elev_px, c(.5, .25, .75), na.rm = TRUE),
    "| training", quantile(elev_tr, c(.5, .25, .75), na.rm = TRUE), "\n")
cat("cor(elevation, ERAMAT) training", round(cor(elev_tr, tr$dat$ERAMAT_1km, use = "complete"), 3),
    "| pixels", round(cor(elev_px, px$X_all$ERAMAT_1km, use = "complete"), 3), "\n")
saveRDS(list(elev_tr = elev_tr, elev_px = elev_px, xy_px = xy, lonlat_tr = vi[, c("lon", "lat")]), file.path(out, "elev_vath_can10.rds"))
cat("DONE\n")
