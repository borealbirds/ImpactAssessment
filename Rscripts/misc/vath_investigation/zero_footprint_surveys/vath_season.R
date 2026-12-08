# ---
# title: VATH zero-footprint surveys, date, time of morning, observer and equipment
# author: Mannfred Boehm
# created: November 24, 2026
# ---
# V5 trains on 1 June-15 July only, -1 to 6 h after sunrise (V5 04.Stratify.R:115-120), so no
# winter survey enters. within that window: were Z surveyed at another point of the season or
# morning, by other observers or with other equipment than their usual 5 matches, and does the
# deficit sit in early June (late arrival up high) or close when matches share the date, hour,
# observer or sensor? each limited match is paired with the same Z rows matched without the limit.
# -> data/zero_footprint/visit_b1.rds, outputs/VATH_zero_footprint_season{,_conditions}.csv
# run from the RProject root, after vath_cache.R:
# Rscript Rscripts/misc/vath_investigation/zero_footprint_surveys/vath_season.R

source(file.path("Rscripts", "misc", "vath_investigation", "zero_footprint_surveys", "vath_setup.R"))


# -----------------------
# survey conditions of the training rows (V5's visit table)

f_v <- file.path(cache_dir, "visit_b1.rds")
if (!file.exists(f_v)) {
  d <- new.env()
  load(file.path("G:/Shared drives/BAM_NationalModels5", "data", "04_NM5.0_data_stratify.Rdata"), envir = d)
  v <- d$visit[match(tr$id, d$visit$id), c("id", "source", "sensor", "tagMethod", "method", "equipment", "date",
                                           "observer", "duration", "distance", "tssr", "jday")]
  rm(d)
  saveRDS(v, f_v)
}
V <- readRDS(f_v)
stopifnot(identical(as.character(V$id), as.character(tr$id)), !anyNA(V$jday), !anyNA(V$tssr))

for (v in c("sensor", "tagMethod", "method", "duration", "distance")) {
  cat("\n", v, "(% of Z, % of D)\n")
  print(round(100 * prop.table(table(V[[v]], ifelse(Z, "Z", "D"), useNA = "ifany"), 2), 1))
}

ob_raw <- trimws(as.character(V$observer))
ob_na  <- is.na(ob_raw) | ob_raw == "" | tolower(ob_raw) %in% c("na", "unknown", "none")
ob     <- ifelse(ob_na, paste0("na_", seq_along(ob_raw)), paste(V$source, ob_raw)) # a missing observer matches no one
win    <- ifelse(V$jday <= 166, "1-15 June", "16 June-15 July")
wk     <- floor((V$jday - 152) / 7)
hr     <- floor(V$tssr)
sens   <- ifelse(is.na(V$sensor), "NA", as.character(V$sensor))


# -----------------------
# Z against its usual 5: conditions

md_all <- match_set(iZ, iD)
ok     <- !is.na(md_all[, 1])
z0     <- iZ[ok]
mi     <- as.vector(md_all[ok, ])
smd    <- function(x) round((mean(x[z0]) - mean(x[mi])) / sd(x[c(iZ, iD)]), 2)
cond   <- function(lab, f, s = NA) data.frame(condition = lab, Z = f(z0), match = f(mi), smd = s)
C <- rbind(
  cond("day of year, median", function(i) median(V$jday[i]), smd(V$jday)),
  cond("% surveyed 1-15 June", function(i) round(100 * mean(V$jday[i] <= 166), 1)),
  cond("hours after sunrise, median", function(i) round(median(V$tssr[i]), 2), smd(V$tssr)),
  cond("% within 1 h of sunrise", function(i) round(100 * mean(V$tssr[i] < 1), 1)),
  cond("duration (min), median", function(i) median(V$duration[i])),
  cond("% known observer", function(i) round(100 * mean(!ob_na[i]), 1)),
  cond("distinct observers", function(i) length(unique(ob[i][!ob_na[i]]))),
  cond("% ARU", function(i) round(100 * mean(grepl("ARU", sens[i], ignore.case = TRUE)), 1)))
cat("\nknown-observer Z rows whose observer also surveyed D:",
    round(100 * mean(ob[z0][!ob_na[z0]] %in% ob[iD]), 1), "%\n")
print(C, row.names = FALSE)
write.csv(C, file.path(out_dir, "VATH_zero_footprint_season_conditions.csv"), row.names = FALSE)


# -----------------------
# ratios: by Z's date and elevation, and matched on date, hour, observer or sensor

sub  <- function(s, lab) ratio_ci(iZ[s], md_all[s, , drop = FALSE], lab)
pair <- function(md_c, lab) {
  ok <- !is.na(md_c[, 1])
  rbind(ratio_ci(iZ[ok], md_c[ok, , drop = FALSE], paste0(lab, ": limited")),
        ratio_ci(iZ[ok], md_all[ok, , drop = FALSE], paste0(lab, ": same rows, unlimited")))
}
hiZ <- eT[iZ] >= 1000
R <- rbind(
  ratio_ci(iZ, md_all, "All Z, usual 5"),
  sub(win[iZ] == "1-15 June", "Z surveyed 1-15 June, usual 5"),
  sub(win[iZ] != "1-15 June", "Z surveyed 16 June-15 July, usual 5"),
  sub(win[iZ] == "1-15 June" & hiZ, "Z 1-15 June, >= 1000 m, usual 5"),
  sub(win[iZ] != "1-15 June" & hiZ, "Z 16 June-15 July, >= 1000 m, usual 5"),
  sub(win[iZ] == "1-15 June" & !hiZ, "Z 1-15 June, < 1000 m, usual 5"),
  sub(win[iZ] != "1-15 June" & !hiZ, "Z 16 June-15 July, < 1000 m, usual 5"),
  pair(match_set(iZ, iD, same = win), "Same half of the window"),
  pair(match_set(iZ, iD, same = wk), "Same week"),
  pair(match_set(iZ, iD, same = hr), "Same hour after sunrise"),
  pair(match_set(iZ, iD, same = sens), "Same sensor"),
  pair(match_set(iZ, iD, same = ob), "Same observer"))
print(R, row.names = FALSE)
write.csv(R, file.path(out_dir, "VATH_zero_footprint_season.csv"), row.names = FALSE)


# -----------------------
# the phenology signal in D alone: density by half of the window and elevation (unmatched)

hiD <- eT[iD] >= 1000
tabP <- do.call(rbind, lapply(c(FALSE, TRUE), function(h) do.call(rbind, lapply(unique(win), function(w) {
  d <- iD[hiD == h & win[iD] == w]
  z <- iZ[hiZ == h & win[iZ] == w]
  data.frame(elev = if (h) ">= 1000 m" else "< 1000 m", window = w, n_D = length(d), n_Z = length(z),
             dens_D = round(100 * mean(dens[d]), 2), dens_Z = round(100 * mean(dens[z]), 2))
}))))
print(tabP, row.names = FALSE) # birds/km2
