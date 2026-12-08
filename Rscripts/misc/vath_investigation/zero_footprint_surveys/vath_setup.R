# ---
# title: VATH zero-footprint surveys, matching
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# sourced by vath_pressures.R and vath_local.R, after vath_cache.R.
# Z = training rows in bootstrap 1's CanHF_1km zero bin, D = the rest. match_set() pairs each row
# of z with its k nearest rows of a pool in importance-weighted standardized distance over the
# model's 29 continuous non-footprint, non-ERA covariates (ERA is misattached in V5 training, PR2),
# among pool rows within cal m of elevation (optionally within rad_km, the same project, or yr
# years). ratio_ci(): offset-corrected density of z over its matches, 90% location bootstrap.

library(gbm)
library(terra)

ia_dir    <- getwd()
inv_dir   <- file.path(ia_dir, "Rscripts", "misc", "vath_investigation")
cache_dir <- file.path(inv_dir, "data", "zero_footprint")
out_dir   <- file.path(inv_dir, "zero_footprint_surveys", "outputs")

tr <- readRDS(file.path(cache_dir, "refit", "train_b1.rds"))
m0 <- readRDS(file.path(cache_dir, "refit", "v5_b1.rds"))
ex <- readRDS(file.path(cache_dir, "vath_cache_extra.rds"))

X    <- tr$dat[, -1]
y    <- tr$dat$count
Z    <- ex$Z
eT   <- ex$elev
PR   <- ex$PR
iZ   <- which(Z)
iD   <- which(!Z)
dens <- y / exp(tr$off_aligned) # birds/ha
xy   <- crds(project(vect(data.frame(lon = tr$lon, lat = tr$lat), geom = c("lon", "lat"), crs = "EPSG:4326"), "EPSG:5072"))


# -----------------------
# matching covariates, weighted by relative influence

fpv  <- c("CanHF_1km", "CanHF_5x5", "CCNL_1km", "canroad_1km", "canroad_5x5")
ri   <- summary(m0, plotit = FALSE, method = relative.influence)
cont <- ri[m0$var.type[match(ri$var, m0$var.names)] == 0 & !ri$var %in% c(fpv, "year") & !grepl("^ERA", ri$var), ]
dv   <- cont$var[sapply(cont$var, function(v) mean(is.na(X[[v]]))) < 0.02] #29
wt   <- cont$rel.inf[match(dv, cont$var)]
wt   <- wt / sum(wt)
med  <- sapply(dv, function(v) median(X[[v]], na.rm = TRUE))
sdv  <- sapply(dv, function(v) sd(X[[v]], na.rm = TRUE))
SX   <- as.matrix(X[, dv])
for (j in seq_along(dv)) {
  x <- SX[, j]
  x[is.na(x)] <- med[j]
  SX[, j] <- (x - med[j]) / sdv[j] * wt[j]
}


# -----------------------
# pressure classes at each survey's 1 km cell

sect8 <- c("crop", "pasture", "built", "roads", "rail", "oil_gas", "mines", "dam_and_associated_reservoir")
road  <- PR$roads > 0
fore  <- PR$forestry_harvest > 0
nav   <- PR$nav_water
oth8  <- rowSums(PR[, setdiff(sect8, "roads")] > 0) > 0
diffuse_only <- !road & !fore & !oth8 # population, lights or navigable water only
hf    <- X$CanHF_1km
low   <- !Z & !is.na(hf) & hf < 2
hi    <- !Z & !is.na(hf) & hf >= 2


# -----------------------
# matching and ratios

match_set <- function(z, pool, cal = 100, k = 5, rad_km = Inf, same = NULL, yr = Inf) {
  md <- matrix(NA_integer_, length(z), k)
  for (j in seq_along(z)) {
    cand <- pool[abs(eT[pool] - eT[z[j]]) <= cal]
    if (is.finite(rad_km)) cand <- cand[sqrt((xy[cand, 1] - xy[z[j], 1])^2 + (xy[cand, 2] - xy[z[j], 2])^2) <= rad_km * 1000]
    if (!is.null(same)) cand <- cand[same[cand] == same[z[j]]]
    if (is.finite(yr)) cand <- cand[abs(tr$year[cand] - tr$year[z[j]]) <= yr]
    if (length(cand) < k) next
    dd <- colSums((t(SX[cand, , drop = FALSE]) - SX[z[j], ])^2)
    md[j, ] <- cand[order(dd)[1:k]]
  }
  md
}

ratio_ci <- function(z, md, lab, nb = 2000) {
  ok <- !is.na(md[, 1])
  z  <- z[ok]
  md <- md[ok, , drop = FALSE]
  by_loc <- split(seq_along(z), tr$loc[z])
  set.seed(11)
  b <- replicate(nb, {
    s <- unlist(by_loc[sample(length(by_loc), replace = TRUE)], use.names = FALSE)
    mean(dens[z[s]]) / mean(dens[md[s, ]])
  })
  km <- sqrt((xy[rep(z, ncol(md)), 1] - xy[as.vector(md), 1])^2 + (xy[rep(z, ncol(md)), 2] - xy[as.vector(md), 2])^2) / 1000
  data.frame(label = lab, n_rows = length(z), unmatched = sum(!ok),
             det_Z = round(100 * mean(y[z] > 0), 1), det_D = round(100 * mean(y[md] > 0), 1),
             ratio = round(mean(dens[z]) / mean(dens[md]), 2),
             q05 = round(unname(quantile(b, .05)), 2), q95 = round(unname(quantile(b, .95)), 2),
             smd_elev = round((mean(eT[z]) - mean(eT[md])) / sd(eT), 2), km_to_match = round(median(km)))
}

zr <- function(pool, lab, ...) ratio_ci(iZ, match_set(iZ, pool, ...), lab)
