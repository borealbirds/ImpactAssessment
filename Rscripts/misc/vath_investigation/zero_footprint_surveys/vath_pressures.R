# ---
# title: VATH zero-footprint surveys, by footprint pressure
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# which kind of disturbed survey carries VATH's surplus over the zero-footprint surveys? each Z
# survey is matched to D restricted to one pressure class at a time (Hirsh-Pearson's 12 layers at
# the survey's 1 km cell), or by CanHF_1km, distance, project or year. also: which other
# pressures does setting CanHF to 0 remove on can10's footprint pixels?
# -> outputs/VATH_zero_footprint_{pressure_composition,by_pressure}.csv, VATH_can10_footprint_pixel_pressures.csv
# run from the RProject root, after vath_cache.R:
# Rscript Rscripts/misc/vath_investigation/zero_footprint_surveys/vath_pressures.R

source(file.path("Rscripts", "misc", "vath_investigation", "zero_footprint_surveys", "vath_setup.R"))


# -----------------------
# which pressures the surveys have

pct  <- function(s, w) round(100 * mean(s[w]), 1)
grps <- list("Z (zero bin)" = Z, "D, CanHF_1km < 2" = low, "D, CanHF_1km >= 2" = hi)
comp <- do.call(rbind, lapply(names(grps), function(g) {
  w <- grps[[g]]
  data.frame(group = g, n = sum(w), road = pct(road, w), forestry = pct(fore, w), other_sector = pct(oth8, w),
             nav_any = pct(nav > 0, w), nav_ge1 = pct(nav >= 1, w), population = pct(PR$population_density > 0, w),
             diffuse_only = pct(diffuse_only, w), median_CanHF_1km = round(median(hf[w]), 2))
}))
print(comp, row.names = FALSE)
write.csv(comp, file.path(out_dir, "VATH_zero_footprint_pressure_composition.csv"), row.names = FALSE)


# -----------------------
# Z against each pool

R <- rbind(
  zr(iD, "All disturbed"), #0.63
  zr(iD[road[iD]], "Road at the cell"),
  zr(iD[!road[iD]], "No road at the cell"),
  zr(iD[fore[iD] & !road[iD]], "Forestry, no road"),
  zr(iD[diffuse_only[iD]], "Population, lights or navigable water only"),
  zr(iD[nav[iD] >= 1], "Navigable water >= 1"),
  zr(iD[nav[iD] > 0 & nav[iD] < 1], "Navigable water in (0, 1)"),
  zr(iD[nav[iD] == 0], "No navigable-water score"),
  zr(iD[low[iD]], "CanHF_1km < 2"),
  zr(iD[hi[iD]], "CanHF_1km >= 2"),
  zr(iD, "Within 25 km", rad_km = 25),
  zr(iD, "Within 10 km", rad_km = 10),
  zr(iD, "Same project", same = tr$project),
  zr(iD, "Within 3 years", yr = 3))

# within D, 2,000 sampled rows each
set.seed(3)
dn <- sample(iD[nav[iD] >= 1], 2000)
set.seed(4)
dr <- sample(iD[road[iD]], 2000)
R <- rbind(R,
  ratio_ci(dn, match_set(dn, iD[nav[iD] == 0]), "Within D: navigable water >= 1 / none"),
  ratio_ci(dr, match_set(dr, iD[!road[iD]]), "Within D: road / no road"))
print(R, row.names = FALSE)
write.csv(R, file.path(out_dir, "VATH_zero_footprint_by_pressure.csv"), row.names = FALSE)


# -----------------------
# can10's footprint pixels (8 sectors, CanHF >= 1)

hp    <- file.path(ia_dir, "data", "raw_data", "hirshpearson")
mos   <- rast(file.path(ia_dir, "data", "raw_data", "covariates_mosaiced", "covariates_mosaiced_2020.tif"))[[1]]
bcrs  <- vect(file.path(ia_dir, "data", "raw_data", "Regions", "BAM_BCR_NationalModel_Unbuffered.shp"))
poly  <- bcrs[bcrs$country == "can" & bcrs$subUnit == 10]
tmpl  <- crop(mos, poly, snap = "out")
inbcr <- values(rasterize(poly, tmpl, touches = TRUE, background = 0), mat = FALSE) == 1
g <- function(l) {
  v <- values(project(rast(file.path(hp, paste0(l, ".tif"))), tmpl, method = "near"), mat = FALSE)
  v[is.na(v)] <- 0
  v
}
fp <- Reduce(`|`, lapply(sect8, function(s) g(s) > 0)) & g("CanHF_1km_morethan1") >= 1 & inbcr
pn <- g("nav_water")[fp]
px <- data.frame(pixels = sum(fp), road = round(100 * mean(g("roads")[fp] > 0), 1),
                 nav_any = round(100 * mean(pn > 0), 1), nav_ge1 = round(100 * mean(pn >= 1), 1),
                 forestry = round(100 * mean(g("forestry_harvest")[fp] > 0), 1),
                 population = round(100 * mean(g("population_density")[fp] > 0), 1))
print(px, row.names = FALSE)
write.csv(px, file.path(out_dir, "VATH_can10_footprint_pixel_pressures.csv"), row.names = FALSE)
