# Refit V5's VATH can10 bootstrap 1 with and without the 22 roadside BBS stops that CanHF_1km
# scores as zero footprint, and compare the prediction at zero footprint. Reproduces V5's
# 06.Bootstrap.R (origin/HEAD 7321b92) brt_boot() exactly; checks the refit against V5's model.
# Fits: with / without the 22 / without 22 random other BBS stops (control), seeds 1-3.
# Evaluated as figure_footprint_scaling.R: the same 5,000 can10 footprint pixels (set.seed(1)),
# densmax cap, V5 range weight, birds = density x 100 summed over km2.
suppressPackageStartupMessages({library(terra); library(gbm); library(dplyr)})
ia  <- "C:/Users/mannf/Drive/boreal_avian_modelling_project/ImpactAssessment"
nm  <- "G:/Shared drives/BAM_NationalModels5"
out <- file.path(ia, "Rscripts/misc/vath_investigation/data/zero_footprint")
fdir <- file.path(out, "refit"); dir.create(fdir, showWarnings = FALSE)
sp <- "VATH"; bcr <- "can10"; year <- 2020; n_px <- 5000L
s_grid  <- seq(0, 1, by = 0.1)
sectors <- c("crop", "pasture", "built", "roads", "rail", "oil_gas", "mines", "dam_and_associated_reservoir")
categorical_responses <- c("ABoVE_1km", "NLCD_1km", "MODISLCC_1km", "MODISLCC_5x5", "SCANFI_1km", "VLCE_1km")
fpv <- c("CanHF_1km", "CanHF_5x5", "CCNL_1km", "canroad_1km", "canroad_5x5")
options(width = 200)
cc <- FALSE; local <- TRUE; ia_dir <- ia
source(file.path(ia, "Rscripts", "12F_predict_species_all_coalitions.R"))  # as_model_factors()
source(file.path(ia, "Rscripts", "12G_gbm_tree_walk.R"))
Rcpp::sourceCpp(file.path(ia, "Rscripts", "12G_gbm_tree_walk.cpp"))
load(file.path(ia, "data", "raw_data", "SpeciesPredictionTruncationValues.Rdata"))   # q.out
cat("gbm", as.character(packageVersion("gbm")), "|", R.version.string, "\n")

# 1. the figure's 5,000 can10 footprint pixels ---------------------------------------------
px_f <- file.path(fdir, "pixels_can10.rds")
if (!file.exists(px_f)) {
  mos  <- rast(file.path(ia, "data/raw_data/covariates_mosaiced", sprintf("covariates_mosaiced_%d.tif", year)))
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
  n_fp  <- length(cells)
  set.seed(1)
  cells <- if (n_fp > n_px) sort(sample(cells, n_px)) else cells
  X_all <- terra::extract(mos, cellFromXY(mos, xyFromCell(tmpl, cells)))
  for (j in seq_along(X_all)) if (is.double(X_all[[j]])) X_all[[j]][is.nan(X_all[[j]])] <- NA_real_
  rr <- rast(file.path(ia, "data/raw_data/v5_gis/ranges", paste0(sp, ".tif")))
  w  <- values(classify(project(rr, tmpl, method = "bilinear"), cbind(NA, 0)), mat = FALSE)[cells]
  saveRDS(list(X_all = X_all, w = w, n_fp = n_fp, n_cells = length(cells)), px_f)
}
px <- readRDS(px_f)
cat("pixels:", px$n_cells, "of", px$n_fp, "footprint km2; in range", sum(px$w > 0), "\n")

# 2. bootstrap 1's training data, built exactly as V5's brt_boot() --------------------------
tr_f <- file.path(fdir, "train_b1.rds"); m0_f <- file.path(fdir, "v5_b1.rds")
if (!file.exists(tr_f)) {
  t0 <- Sys.time()
  e <- new.env(); load(file.path(nm, "output/06_bootstraps", sp, paste0(sp, "_", bcr, ".Rdata")), envir = e)
  saveRDS(e$b.list[[1]], m0_f); rm(e); gc(verbose = FALSE)
  m0 <- readRDS(m0_f)
  d <- new.env(); load(file.path(nm, "data/04_NM5.0_data_stratify.Rdata"), envir = d)
  cat("loaded in", format(round(Sys.time() - t0, 1)), "\n")
  bcrlist <- d$bcrlist; bootlist <- d$bootlist; bird <- d$bird; cov <- d$cov; visit <- d$visit; offsets <- d$offsets
  rm(d); gc(verbose = FALSE)
  i <- 1L; bcr.i <- bcr; spp.i <- sp
  covsnew.i <- data.frame(var = m0$var.names)
  # --- V5 06.Bootstrap.R lines 88-105, verbatim ---
  visit.i <- bcrlist[bcrlist[,bcr.i]>0, c("id", bcr.i)] |>
    dplyr::filter(id %in% bootlist[[i + 2]])
  bird.i <- bird[as.character(visit.i$id), spp.i]
  cov.i <- cov[cov$id %in% visit.i$id, colnames(cov) %in% covsnew.i$var]
  year.i <- visit[visit$id %in% visit.i$id, "year"]
  dat.i <- cbind(bird.i, year.i, cov.i) |>
    rename(count = bird.i)
  off.i <- offsets[offsets$id %in% visit.i$id, spp.i]
  # ---
  ord <- list(bcrlist = visit.i$id, cov = cov$id[cov$id %in% visit.i$id],
              visit = visit$id[visit$id %in% visit.i$id], offsets = offsets$id[offsets$id %in% visit.i$id])
  same_order <- sapply(ord[-1], identical, ord$bcrlist)
  saveRDS(list(dat = dat.i, off = off.i, id = visit.i$id, same_order = same_order,
               off_aligned = offsets[[spp.i]][match(visit.i$id, offsets$id)],
               off_ids = ord$offsets, bcr_code = visit.i[[bcr.i]],
               source = visit$source[match(visit.i$id, visit$id)],
               loc = visit$location[match(visit.i$id, visit$id)],
               project = visit$project[match(visit.i$id, visit$id)]), tr_f)
  rm(bcrlist, bootlist, bird, cov, visit, offsets); gc(verbose = FALSE)
}
m0 <- readRDS(m0_f); tr <- readRDS(tr_f)
cat("rows", nrow(tr$dat), "| model nTrain", m0$nTrain, "| row orders identical across V5's objects:",
    paste(names(tr$same_order), tr$same_order, collapse = ", "), "\n")
cat("columns match var.names:", identical(names(tr$dat)[-1], m0$var.names), "\n")
cat(sprintf("V5 settings: n.trees %d, shrinkage %g, depth %d, bag %g, minobs %d\n", m0$n.trees, m0$shrinkage,
            m0$interaction.depth, m0$bag.fraction, m0$n.minobsinnode))
stopifnot(tr$same_order[c("cov", "visit")], identical(names(tr$dat)[-1], m0$var.names))
cat("\n== offsets as V5 pairs them (offsets' own row order) vs matched by survey id ==\n")
cat("bcrlist codes among the rows:\n"); print(table(tr$bcr_code))
mis <- tr$off != tr$off_aligned
cat(sprintf("rows whose offset belongs to another survey: %d of %d (%.1f%%); id differs at %d rows; first at row %d\n",
            sum(mis), length(mis), 100 * mean(mis), sum(tr$off_ids != tr$id), which(tr$off_ids != tr$id)[1]))
cat(sprintf("cor(V5 offset, own offset) = %.3f; mean |difference| = %.3f (log scale); sd of own offsets = %.3f\n",
            cor(tr$off, tr$off_aligned), mean(abs(tr$off - tr$off_aligned)), sd(tr$off_aligned)))
cat("misaligned share by source:\n"); print(round(tapply(mis, tr$source, mean), 3)); print(table(tr$source))
cat("same multiset of offsets:", isTRUE(all.equal(sort(tr$off), sort(tr$off_aligned))), "\n")
if (Sys.getenv("STAGE") == "diag") quit(save = "no")

# 3. which rows to drop ---------------------------------------------------------------------
V <- readRDS(file.path(out, "v5_surveys_can10_VATH_flagged.rds"))
drop22  <- unique(V$location[grepl("BBS", V$project) & V$hf1])
bbs_b1  <- unique(tr$loc[grepl("BBS", tr$project)])
set.seed(99)
ctrl22  <- sample(setdiff(bbs_b1, drop22), length(drop22))
cat(sprintf("the 22: %d locations, %d of bootstrap 1's rows, VATH detected in %d | control: %d rows, VATH in %d | BBS locations in b1 %d\n",
            length(drop22), sum(tr$loc %in% drop22), sum(tr$dat$count[tr$loc %in% drop22] > 0),
            sum(tr$loc %in% ctrl22), sum(tr$dat$count[tr$loc %in% ctrl22] > 0), length(bbs_b1)))
stopifnot(length(drop22) == 22)

# 4. fits -------------------------------------------------------------------------------------
fit_one <- function(dat.i, off.i, seed) {          # V5 06.Bootstrap.R lines 111-119
  set.seed(seed)
  gbm::gbm(dat.i$count ~ . + offset(off.i), data = dat.i[, -1], n.trees = m0$n.trees,
           interaction.depth = 3, shrinkage = m0$shrinkage, distribution = "poisson",
           keep.data = FALSE, n.cores = 1)
}
specs <- expand.grid(set = c("with", "without_22", "control_22"), seed = 1:3, stringsAsFactors = FALSE)
specs <- specs[order(specs$seed != 1, match(specs$set, c("with", "without_22", "control_22"))), ]
fits <- list(V5_b1 = m0)
for (k in seq_len(nrow(specs))) {
  lab <- sprintf("%s_s%d", specs$set[k], specs$seed[k]); f <- file.path(fdir, paste0(lab, ".rds"))
  if (!file.exists(f)) {
    rows <- switch(specs$set[k], with = rep(TRUE, nrow(tr$dat)),
                   without_22 = !(tr$loc %in% drop22), control_22 = !(tr$loc %in% ctrl22))
    t0 <- Sys.time()
    m  <- fit_one(tr$dat[rows, ], tr$off[rows], specs$seed[k])
    saveRDS(m, f)
    cat(lab, "fitted on", sum(rows), "rows in", format(round(Sys.time() - t0, 1)), "\n")
  }
  fits[[lab]] <- readRDS(f)
  if (lab == "with_s1") {
    cat("REPRODUCTION: trees identical to V5's bootstrap 1:", identical(fits[[lab]]$trees, m0$trees),
        "| initF", m0$initF, "vs", fits[[lab]]$initF, "\n")
  }
}

# 5. prediction at zero footprint on the figure's pixels -----------------------------------
keep    <- px$w > 0
densmax <- q.out$densmax[q.out$spp == sp]
evalm <- function(m, lab) {
  vars <- m$var.names
  X    <- px$X_all[keep, vars, drop = FALSE]
  Xf   <- as_model_factors(X, m, intersect(vars, categorical_responses))
  D    <- gbm_design(m, Xf)
  gbm_check_fast(m, Xf, D, label = lab)
  dist_b <- intersect(fpv, vars)
  f  <- function(Ds) sum(pmin(gbm_predict_design(m, Ds), densmax) * px$w[keep] * 100) / px$n_cells
  cu <- vapply(s_grid, function(s) { Ds <- D; Ds[, dist_b] <- if (s == 0) 0 else D[, dist_b] * s; f(Ds) }, 0)
  Dh <- D; Dh[, "CanHF_1km"] <- 0
  c(setNames(cu, sprintf("s%.1f", s_grid)), hf0 = f(Dh))
}
res <- t(sapply(names(fits), function(l) evalm(fits[[l]], l)))
tab <- data.frame(fit = rownames(res), dens_obs = res[, "s1.0"], dens_0 = res[, "s0.0"], dens_0.1 = res[, "s0.1"],
                  dens_hf0 = res[, "hf0"],
                  direct_birds = (res[, "s1.0"] - res[, "s0.0"]) * px$n_fp,
                  hf1_alone_birds = (res[, "s1.0"] - res[, "hf0"]) * px$n_fp,
                  obs_over_d0 = res[, "s1.0"] / res[, "s0.0"], row.names = NULL)
write.csv(tab, file.path(fdir, "refit_bbs_results.csv"), row.names = FALSE)
write.csv(data.frame(fit = rownames(res), res, row.names = NULL), file.path(fdir, "refit_bbs_curves.csv"), row.names = FALSE)
cat("\nbirds per footprint km2 (dens_*) and birds over can10's footprint:\n")
print(mutate(tab, across(starts_with("dens"), \(x) round(x, 3)), across(ends_with("birds"), round),
             obs_over_d0 = round(obs_over_d0, 3)))
cat("\npaired by seed (minus 'with'):\n")
for (sd in 1:3) for (st in c("without_22", "control_22")) {
  a <- tab[tab$fit == sprintf("with_s%d", sd), ]; b <- tab[tab$fit == sprintf("%s_s%d", st, sd), ]
  if (nrow(a) && nrow(b)) cat(sprintf("seed %d %-10s direct %+8.0f  CanHF_1km alone %+8.0f  dens_0 %+.4f  dens_obs %+.4f\n", sd, st,
                                      b$direct_birds - a$direct_birds, b$hf1_alone_birds - a$hf1_alone_birds,
                                      b$dens_0 - a$dens_0, b$dens_obs - a$dens_obs))
}
cat("DONE\n")
