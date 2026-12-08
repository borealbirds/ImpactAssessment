# ---
# title: VATH zero-footprint surveys, distance to streams
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# are BC's zero-footprint surveys farther from creeks than their lookalikes, and does matching on
# that close the deficit? each BC Z survey gets its 20 nearest BC D lookalikes (match_set, k = 20;
# the first 5 are the usual match). streams: BC Freshwater Atlas (1:20,000) from DataBC's WFS,
# single-line creeks and river centrelines only (edge types 1000-1150, 1250, 1350; no lake or
# wetland skeletons, connectors or ditches), fetched in 20 km tiles around these surveys only.
# distances are exact to 2 km, censored beyond.
# -> data/zero_footprint/fwa_stream_dist.rds, outputs/VATH_zero_footprint_streams{,_bins,_precision}.csv
# run from the RProject root, after vath_cache.R:
# Rscript Rscripts/misc/vath_investigation/zero_footprint_surveys/vath_streams.R

source(file.path("Rscripts", "misc", "vath_investigation", "zero_footprint_surveys", "vath_setup.R"))


# -----------------------
# BC Z surveys and their 20 nearest BC lookalikes

pts    <- vect(data.frame(lon = tr$lon, lat = tr$lat), geom = c("lon", "lat"), crs = "EPSG:4326")
bc     <- vect(file.path(inv_dir, "data", "bc_boundary.gpkg"))
inbc   <- !is.na(terra::extract(bc[, 1], project(pts, crs(bc)))[, 2])
zb     <- iZ[inbc[iZ]] #591
md_any <- match_set(zb, iD) # the usual match, D anywhere
M20    <- match_set(zb, iD[inbc[iD]], k = 20)
ok     <- !is.na(M20[, 1])
zb     <- zb[ok]
md_any <- md_any[ok, , drop = FALSE]
M20    <- M20[ok, , drop = FALSE]
need   <- unique(c(zb, as.vector(M20)))
cat("BC Z with 20 lookalikes:", length(zb), "| surveys needing a stream distance:", length(need), "\n")


# -----------------------
# stream distances, fetched around these surveys only

buf  <- 2000
key  <- sprintf("%.6f_%.6f", tr$lon, tr$lat)
f_sd <- file.path(cache_dir, "fwa_stream_dist.rds")
S    <- if (file.exists(f_sd)) readRDS(f_sd) else data.frame(key = character(), dist = numeric(), dist_o3 = numeric())
todo <- setdiff(unique(key[need]), S$key)
if (length(todo)) xy3 <- crds(project(pts[match(todo, key)], "EPSG:3005"))

wfs  <- paste0("https://openmaps.gov.bc.ca/geo/pub/wfs?service=WFS&version=2.0.0&request=GetFeature",
               "&typeNames=pub:WHSE_BASEMAPPING.FWA_STREAM_NETWORKS_SP&outputFormat=application/json",
               "&srsName=EPSG:3005&count=10000&propertyName=GEOMETRY,EDGE_TYPE,STREAM_ORDER&CQL_FILTER=")
fetch <- function(bb) {
  q  <- sprintf("EDGE_TYPE IN (1000,1050,1100,1150,1250,1350) AND BBOX(GEOMETRY,%.0f,%.0f,%.0f,%.0f,'EPSG:3005')", bb[1], bb[2], bb[3], bb[4])
  tf <- tempfile(fileext = ".json")
  on.exit(unlink(tf))
  for (a in 1:4) {
    r <- try(download.file(paste0(wfs, URLencode(q, reserved = TRUE)), tf, quiet = TRUE, mode = "wb"), silent = TRUE)
    if (!inherits(r, "try-error")) break
    if (a == 4) stop("WFS request failed: ", q)
    Sys.sleep(10 * a)
  }
  if (grepl('"numberReturned":0', paste(readLines(tf, warn = FALSE), collapse = ""), fixed = TRUE)) return(NULL)
  vect(tf)
}
near <- function(p, l) if (is.null(l) || nrow(l) == 0) rep(buf, nrow(p)) else pmin(apply(distance(p, l), 1, min), buf)
group <- function(idx) {
  bb <- c(min(xy3[idx, 1]) - buf, min(xy3[idx, 2]) - buf, max(xy3[idx, 1]) + buf, max(xy3[idx, 2]) + buf)
  l  <- fetch(bb)
  if (!is.null(l) && nrow(l) >= 10000 && length(idx) > 1) {
    ax <- if (diff(range(xy3[idx, 1])) >= diff(range(xy3[idx, 2]))) 1 else 2
    h  <- xy3[idx, ax] <= median(xy3[idx, ax])
    return(rbind(group(idx[h]), group(idx[!h])))
  }
  if (!is.null(l) && nrow(l) >= 10000) stop("10,000-feature cap hit at one survey")
  p <- vect(xy3[idx, , drop = FALSE], crs = "EPSG:3005")
  data.frame(key = todo[idx], dist = near(p, l), dist_o3 = near(p, if (is.null(l)) l else l[which(l$STREAM_ORDER >= 3), ]))
}

tile <- if (length(todo)) split(seq_along(todo), paste(floor(xy3[, 1] / 2e4), floor(xy3[, 2] / 2e4))) else list()
t0   <- Sys.time()
cat(length(todo), "locations to fetch in", length(tile), "tiles\n")
for (g in seq_along(tile)) {
  S <- rbind(S, group(tile[[g]]))
  saveRDS(S, f_sd)
  if (g %% 25 == 0) cat(g, "tiles,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
sdist <- S$dist[match(key, S$key)]
so3   <- S$dist_o3[match(key, S$key)]
ls    <- log10(sdist + 10)
stopifnot(!anyNA(sdist[need]))


# -----------------------
# coordinate precision (sub-km distances need GPS-located surveys)

rnd     <- function(x, d) abs(x * 10^d - round(x * 10^d)) < 1e-6
coarse3 <- rnd(tr$lat, 3) & rnd(tr$lon, 3) # <= 3 decimals, ~100 m
coarse2 <- rnd(tr$lat, 2) & rnd(tr$lon, 2) # ~1 km
tp <- sort(table(tr$project[need]), decreasing = TRUE)
tabP <- do.call(rbind, lapply(names(tp)[1:min(10, length(tp))], function(p) {
  w <- need[tr$project[need] == p]
  data.frame(project = p, surveys = length(w), Z = sum(Z[w]), pct_3dec = round(100 * mean(coarse3[w]), 1), pct_2dec = round(100 * mean(coarse2[w]), 1))
}))
print(tabP, row.names = FALSE)
write.csv(tabP, file.path(out_dir, "VATH_zero_footprint_streams_precision.csv"), row.names = FALSE)


# -----------------------
# Z against 5 of its 20 lookalikes, picked by habitat rank, at random, or by stream distance

pick <- function(score, keep = rep(TRUE, length(y))) t(vapply(seq_along(zb), function(j) {
  c <- M20[j, ]
  c <- c[keep[c]]
  if (!keep[zb[j]] || length(c) < 5) return(rep(NA_integer_, 5))
  c[order(score(c, zb[j]))[1:5]]
}, integer(5)))
sstat <- function(md, lab) {
  ok <- !is.na(md[, 1])
  z  <- zb[ok]
  m  <- md[ok, , drop = FALSE]
  cbind(ratio_ci(z, m, lab),
        stream_med_Z = round(median(sdist[z])), stream_med_match = round(median(sdist[m])),
        within100_Z = round(100 * mean(sdist[z] < 100), 1), within100_match = round(100 * mean(sdist[m] < 100), 1),
        order3_med_Z = round(median(so3[z])), order3_med_match = round(median(so3[m])),
        smd_logstream = round((mean(ls[z]) - mean(ls[m])) / sd(ls[need]), 2))
}
by_rank   <- function(c, z) seq_along(c)
by_stream <- function(c, z) abs(ls[c] - ls[z]) # ties keep habitat rank
set.seed(5)
R <- rbind(
  sstat(md_any, "BC Z, usual 5, D anywhere"),
  sstat(pick(by_rank), "BC Z, usual 5 of BC D"),
  sstat(pick(function(c, z) runif(length(c))), "BC Z, random 5 of 20"),
  sstat(pick(by_stream), "BC Z, 5 of 20 nearest in stream distance"),
  sstat(pick(by_rank, keep = !coarse3), "BC Z, usual 5, GPS-precise only"),
  sstat(pick(by_stream, keep = !coarse3), "BC Z, 5 of 20 by stream distance, GPS-precise only"))
print(R, row.names = FALSE)
write.csv(R, file.path(out_dir, "VATH_zero_footprint_streams.csv"), row.names = FALSE)


# -----------------------
# VATH by stream distance: BC Z and their lookalikes (unmatched within each band)

dU  <- unique(as.vector(M20))
bin <- cut(sdist, c(0, 100, 250, 500, 1000, Inf), right = FALSE, labels = c("<100", "100-250", "250-500", "500-1000", ">=1000"))
tabB <- do.call(rbind, lapply(levels(bin), function(b) {
  z <- zb[!is.na(bin[zb]) & bin[zb] == b]
  d <- dU[!is.na(bin[dU]) & bin[dU] == b]
  data.frame(stream_m = b, n_Z = length(z), n_D = length(d), det_Z = round(100 * mean(y[z] > 0), 1), det_D = round(100 * mean(y[d] > 0), 1),
             dens_Z = round(100 * mean(dens[z]), 2), dens_D = round(100 * mean(dens[d]), 2))
}))
print(tabB, row.names = FALSE) # dens in birds/km2
write.csv(tabB, file.path(out_dir, "VATH_zero_footprint_streams_bins.csv"), row.names = FALSE)
