# ---
# title: refit V5's bootstraps with aligned offsets
# author: Mannfred Boehm + claude opus5.5
# created: November 20, 2026
# ---
#
# for each priority species x affected BCR, this script refits V5's 32 bootstraps (06.Bootstrap.R)
# with every survey given its own offset, then predicts 2020 density and sums each bootstrap into a
# BCR population, the same way PR1_offset_refit_observed.R does
#
# what differs from V5 (V5's data, surveys per bootstrap, seeds and gbm settings are kept):
#   offsets        offsets[match(visit.i$id, offsets$id), spp] instead of V5's positional pairing
#
# TUNE=0 (default) keeps V5's learning rate, trees and covariates, read from its stored bootstraps,
# so aligned - V5 is the effect of the offsets alone, paired bootstrap by bootstrap. V5 tuned once
# (on bootstrap 1) and reused those settings for all 32, so its 95% CI is a fixed-settings CI too
#
# TUNE=1 also reruns V5's tuning (05.Tune.R) with the aligned offsets, for spot checks:
#   learning rate  05.Tune's search on bootstrap 1 (start at 0.001, /10 below 1000 trees,
#                  x10 at 10000 trees, /2 when it oscillates; 1e-5 to 0.01)
#   trees          gbm.step's cross-validated optimum
#   covariates     rel.inf >= 0.1% in the re-tuned model, plus year (06.Bootstrap step 7)
# so aligned - V5 is then the effect of fixing the offsets in a full rerun of V5
#
# skipped BCRs, where no training row carries another survey's offset (aligned = V5 there):
# can11, can41, can42, can60, can61, can80 (PR1_visit_mismatch_test.R); the tune step re-checks
#
# OFFSETS=v5 reruns everything with V5's positional offsets: it should reproduce V5's stored trees
# (and with TUNE=1 its learning rate, trees and covariates), which checks this port of V5's code
#
# steps (95CI_check_retune.sh submits them from Rscripts/misc/v5_upstream):
#   plan     task table (priority species x affected BCR), on the login node
#   tune     one task per species x BCR, 1 core: the settings to fit with (minutes with TUNE=0)
#   fit      32 bootstraps, prediction, V5 truncation, weight.tif; starts when its own tune task ends
#   summary  two CSVs
#
# outputs (offset_test/{v5settings,retune}_{OFFSETS}/):
#   tasks.csv; tuning/, fits/, results/ per species x BCR
#   summary/tuning_vs_v5.csv  per species x BCR: V5's and the fitted learning rate, trees and
#                             covariates, cross-validated deviance and correlation (TUNE=1), % of
#                             training rows with another survey's offset
#   summary/population.csv    per species x BCR x bootstrap: aligned and V5 populations (birds)


nm_root  <- "/home/mannfred/projects/def-ecknight/NationalModels"
prod_dir <- "/home/mannfred/scratch/impact_assessment"
year     <- 2020L
n_boot   <- 32L
step     <- Sys.getenv("STEP")
offsets_mode <- Sys.getenv("OFFSETS", "matched")
tune_mode <- Sys.getenv("TUNE", "0")
n_cores  <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))

if (!step %in% c("plan", "tune", "fit", "summary")) stop("STEP must be plan, tune, fit or summary; got '", step, "'")
if (!offsets_mode %in% c("matched", "v5")) stop("OFFSETS must be matched or v5; got '", offsets_mode, "'")
if (!tune_mode %in% c("0", "1")) stop("TUNE must be 0 or 1; got '", tune_mode, "'")
if (step != "plan" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("runs on Fir: cd Rscripts/misc/v5_upstream && bash 95CI_check_retune.sh")
retune <- tune_mode == "1"

out_dir   <- file.path(prod_dir, "offset_test", paste0(if (retune) "retune_" else "v5settings_", offsets_mode))
pred_dir  <- file.path(prod_dir, "data/derived_data/predictions")
task_f    <- file.path(out_dir, "tasks.csv")
species_f <- file.path(prod_dir, "Rscripts/misc/v5_upstream/species_priority55.txt")
data_f    <- file.path(prod_dir, "data/raw_data/04_NM5.0_data_stratify.Rdata")
unaffected_bcrs <- c("can11", "can41", "can42", "can60", "can61", "can80")
categorical_responses <- c("ABoVE_1km", "NLCD_1km", "MODISLCC_1km", "MODISLCC_5x5", "SCANFI_1km", "VLCE_1km")

tune_path   <- function(sp, b) file.path(out_dir, "tuning", paste0(sp, "_", b, ".rds"))
fit_path    <- function(sp, b) file.path(out_dir, "fits", paste0(sp, "_", b, ".Rdata"))
res_path    <- function(sp, b) file.path(out_dir, "results", paste0(sp, "_", b, ".rds"))
stored_path <- function(sp, b) file.path(nm_root, "output/06_bootstraps", sp, paste0(sp, "_", b, ".Rdata"))
obs_path    <- function(sp, b) file.path(pred_dir, sp, b, year, "observed_bootstraps.tif")
weight_path <- function(sp, b) file.path(pred_dir, sp, b, year, "weight.tif")
load_blist  <- function(f) { e <- new.env(parent = emptyenv()); load(f, envir = e); e$b.list }

# a job killed partway through a write leaves only a _tmp file behind
save_atomic <- function(write_fun, f) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  tmp <- sub("(\\.[A-Za-z]+)$", "_tmp\\1", f)
  write_fun(tmp)
  if (!file.rename(tmp, f)) stop("could not move ", tmp, " into place")
}

check_workers <- function(res, what) {
  died <- vapply(res, is.null, logical(1L))
  if (any(died)) stop(what, ": ", sum(died), " worker(s) died without a result (out of memory? check the log for oom_kill)")
  bad <- vapply(res, inherits, logical(1L), "try-error")
  if (any(bad)) stop(what, ": ", sum(bad), " worker(s) failed: ", as.character(res[[which(bad)[1L]]]))
}

# 12C's weight on this grid (range x not-water x inside data limit x inside the BCR), as 12F reads it
read_weight <- function(sp, b, grid) {
  w <- terra::rast(weight_path(sp, b))
  if (!identical(names(w)[1], "weight_v3_touches"))
    stop(weight_path(sp, b), " is stale (band '", names(w)[1], "'): rebuild it with 12C")
  if (!isTRUE(terra::compareGeom(w, grid, stopOnError = FALSE))) w <- terra::resample(w, grid, method = "near")
  w
}

# birds over the BCR, per layer: density (birds/ha) x 100 per 1 km2 cell, weighted by w
birds <- function(stack, w) unname(terra::global(stack * w, "sum", na.rm = TRUE)[, 1]) * 100

# bootstrap i's surveys in this BCR, in bcrlist's order; i = 0 is tuning's bootlist$b1 (05.Tune step 2)
boot_ids <- function(d, b, i) {
  keep <- if (i == 0L) d$bootlist$b1 else d$bootlist[[i + 2L]]
  d$bcrlist$id[d$bcrlist[[b]] > 0 & d$bcrlist$id %in% keep]
}

# V5's offsets (paired by position) or each survey's own (matched by id)
boot_offsets <- function(d, ids, sp) {
  if (offsets_mode == "v5") d$offsets[[sp]][d$offsets$id %in% ids] else d$offsets[[sp]][match(ids, d$offsets$id)]
}

check_order <- function(d, ids, i) {
  if (!identical(d$cov$id[d$cov$id %in% ids], ids) || !identical(d$visit$id[d$visit$id %in% ids], ids))
    stop("bootstrap ", i, ": cov or visit is not in bcrlist's order, so V5's cbind() is wrong too")
}


# ------------------------------------------------------------------
# STEP plan: priority species x BCRs with a production prediction, minus the unaffected BCRs

if (step == "plan") {
  species_vec <- scan(species_f, what = "", comment.char = "#", quiet = TRUE)
  tasks <- do.call(rbind, lapply(species_vec, function(sp) {
    b <- list.dirs(file.path(pred_dir, sp), full.names = FALSE, recursive = FALSE)
    b <- b[!b %in% unaffected_bcrs & file.exists(obs_path(sp, b)) & file.exists(weight_path(sp, b)) &
           file.exists(stored_path(sp, b))]
    if (length(b)) data.frame(species = sp, bcr = b)
  }))
  tasks <- cbind(task = seq_len(nrow(tasks)), tasks)

  no_pred <- species_vec[!dir.exists(file.path(pred_dir, species_vec))]
  if (length(no_pred)) message("WARNING no predictions folder: ", paste(no_pred, collapse = ", "))
  none <- setdiff(species_vec, c(tasks$species, no_pred))
  if (length(none)) message("only unaffected BCRs (aligned = V5 everywhere): ", paste(none, collapse = ", "))

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(task_f)) {
    old <- read.csv(task_f)
    if (!identical(old$species, tasks$species) || !identical(old$bcr, tasks$bcr))
      stop(task_f, " exists with a different task list: rm it to replan (array indices would shift)")
  } else {
    write.csv(tasks, task_f, row.names = FALSE, quote = FALSE)
  }
  message(nrow(tasks), " tasks over ", length(unique(tasks$species)), " species: ", task_f)
  cat(nrow(tasks), "\n", sep = "")
}


# ------------------------------------------------------------------
# this array task's species x BCR

if (step %in% c("tune", "fit")) {
  tasks <- read.csv(task_f)
  k <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
  if (is.na(k) || k < 1L || k > nrow(tasks)) stop("array task ", k, " has no species x BCR (", nrow(tasks), " tasks)")
  species <- tasks$species[k]
  bcr     <- tasks$bcr[k]
  message(Sys.time(), " | STEP=", step, " OFFSETS=", offsets_mode, " TUNE=", tune_mode, " species=", species, " bcr=", bcr, " cores=", n_cores)
}


# ------------------------------------------------------------------
# STEP tune: V5's settings (TUNE=0), or 05.Tune.R's brt_tune() on bootstrap 1, then 06.Bootstrap's
# choice of lr, trees, covariates (TUNE=1)

if (step == "tune" && file.exists(tune_path(species, bcr))) message(tune_path(species, bcr), " exists: nothing to do")

if (step == "tune" && !file.exists(tune_path(species, bcr))) {
  suppressPackageStartupMessages({ library(dplyr); library(Matrix) })
  if (retune) suppressPackageStartupMessages(library(dismo))
  t0 <- proc.time()

  # V5's parameters, from its stored bootstraps
  stored <- Filter(Negate(is.null), load_blist(stored_path(species, bcr)))
  v5 <- list(lr = stored[[1]]$shrinkage, trees = stored[[1]]$n.trees, vars = stored[[1]]$var.names)
  same <- vapply(stored, function(m) identical(m$shrinkage, v5$lr) && identical(m$n.trees, v5$trees) &&
                   identical(m$var.names, v5$vars), logical(1L))
  if (!all(same)) stop("V5's stored bootstraps for ", species, " ", bcr, " do not share one learning rate, tree count and covariate set")
  message(Sys.time(), " | V5 settings: ", v5$trees, " trees, shrinkage ", v5$lr, ", ", length(v5$vars), " variables (",
          length(stored), " stored bootstraps)")
  rm(stored); invisible(gc())
  v5_tune_f <- file.path(nm_root, "output/05_tuning", species, paste0("ModelTuning_", species, "_", bcr, ".csv"))
  v5_tune   <- if (file.exists(v5_tune_f)) read.csv(v5_tune_f) else NULL
  first_num <- function(x) if (length(x)) as.numeric(x[1]) else NA_real_

  d <- new.env(); load(data_f, envir = d)
  message(Sys.time(), " | loaded ", data_f)

  # % of training rows that carry another survey's offset under V5's pairing: tuning, then bootstraps 1-32
  pct_other <- vapply(0:n_boot, function(i) {
    ids <- boot_ids(d, bcr, i)
    o   <- d$offsets$id[d$offsets$id %in% ids]
    if (length(o) != length(ids)) NA_real_ else 100 * mean(o != ids)
  }, numeric(1L))
  unaffected <- isTRUE(all(pct_other == 0))
  message(Sys.time(), " | % of rows with another survey's offset: tuning sample ", round(pct_other[1], 2),
          ", bootstraps ", round(min(pct_other[-1]), 2), "-", round(max(pct_other[-1]), 2))

  tune <- list(tuned = NA, lr = v5$lr, trees = v5$trees, keep = NULL, cv = NULL, contributions = NULL)
  if (unaffected) message(Sys.time(), " | no training row carries another survey's offset: aligned = V5, not tuned")
  if (!unaffected && !retune) message(Sys.time(), " | TUNE=0: V5's learning rate, trees and covariates")

  if (!unaffected && retune) {
    # this BCR's covariates (05.Tune step 4)
    covs_bcr <- d$covlist[d$covlist$bcr == bcr, setdiff(names(d$covlist), "bcr")]
    if (nrow(covs_bcr) != 1L) stop("covlist has ", nrow(covs_bcr), " rows for ", bcr)
    covs_bcr <- names(covs_bcr)[unlist(covs_bcr) %in% TRUE]

    # 05.Tune.R steps 2-8 (verbatim except the offsets)
    ids    <- boot_ids(d, bcr, 0L)
    bird.i <- d$bird[as.character(ids), species]
    cov.i  <- d$cov[d$cov$id %in% ids, colnames(d$cov) %in% covs_bcr]
    meth.i <- d$visit[d$visit$id %in% ids, "method"]
    year.i <- d$visit[d$visit$id %in% ids, "year"]
    dat.i  <- cbind(bird.i, year.i, meth.i, cov.i) |>
      dplyr::rename(count = bird.i)
    q99 <- round(quantile(dat.i$count, 0.999))
    dat.i$count <- ifelse(dat.i$count > q99, q99, dat.i$count)
    if (species == "CAWA") dat.i <- dat.i[, names(dat.i) != "VLCE_1km"]
    check_order(d, ids, 0L)
    off.i <- boot_offsets(d, ids, species)
    if (anyNA(off.i) || length(off.i) != nrow(dat.i)) stop("offsets do not cover bootstrap 1's surveys")
    rm(bird.i, cov.i, meth.i, year.i); invisible(gc())

    # 05.Tune.R step 10: learning-rate search (V5's loop, capped at 25 rounds)
    lr.min <- 1e-5
    lr.max <- 0.01
    lr.i   <- 0.001
    gbm_step <- function(lr) {
      set.seed(1234)
      try(dismo::gbm.step(data = dat.i, gbm.x = c(2:ncol(dat.i)), gbm.y = 1, offset = off.i,
                          tree.complexity = 3, learning.rate = lr, family = "poisson", plot.main = FALSE))
    }
    n_trees <- function(m) if (is.null(m) || inherits(m, "try-error")) 0 else m$n.trees

    m.i     <- gbm_step(lr.i)
    trees.i <- n_trees(m.i)
    message(Sys.time(), " | lr ", lr.i, ": ", trees.i, " trees")
    n_try <- 1L
    while (((trees.i < 1000 & lr.i > lr.min) | (trees.i == 10000 & lr.i < lr.max)) && n_try < 25L) {
      if (trees.i < 1000) lr.i <- lr.i / 10
      if (trees.i == 10000 & lr.i < lr.max) lr.i <- lr.i * 10
      m.i <- gbm_step(lr.i)
      try(if ((trees.i == 10000 & m.i$n.trees < 1000) | (trees.i < 1000 & m.i$n.trees == 10000)) {
        lr.i <- lr.i / 2
        m.i  <- gbm_step(lr.i)
      })
      trees.i <- n_trees(m.i)
      n_try   <- n_try + 1L
      message(Sys.time(), " | lr ", lr.i, ": ", trees.i, " trees")
    }

    # 06.Bootstrap.R steps 3, 7, 8: a failed tune falls back to lr 1e-5, 9999 trees, every covariate
    if (is.null(m.i) || inherits(m.i, "try-error")) {
      tune <- list(tuned = FALSE, lr = 1e-05, trees = 9999, keep = covs_bcr, cv = NULL, contributions = NULL)
    } else {
      contrib <- m.i$contributions
      tune <- list(tuned = TRUE, lr = lr.i, trees = m.i$n.trees,
                   keep = as.character(contrib$var)[contrib$rel.inf >= 0.1 | contrib$var %in% c("year", "method")],
                   cv = m.i$cv.statistics, contributions = contrib)
    }
    rm(m.i, dat.i); invisible(gc())
  }

  # the bootstraps' columns: year, then the kept covariates in cov's order (06.Bootstrap steps 8-10)
  vars_fit <- if (unaffected || !retune) v5$vars else c("year", colnames(d$cov)[colnames(d$cov) %in% tune$keep])
  rm(d); invisible(gc())

  record <- data.frame(
    species = species, bcr = bcr, offsets = offsets_mode, retune = retune, unaffected = unaffected, tuned = tune$tuned,
    pct_rows_other_offset_tuning = round(pct_other[1], 2),
    pct_rows_other_offset_boots  = round(mean(pct_other[-1]), 2),
    v5_lr = v5$lr, lr = tune$lr, v5_trees = v5$trees, trees = tune$trees,
    v5_n_vars = length(v5$vars), n_vars = length(vars_fit),
    vars_dropped = paste(setdiff(v5$vars, vars_fit), collapse = ";"),
    vars_added   = paste(setdiff(vars_fit, v5$vars), collapse = ";"),
    v5_cv_deviance    = first_num(v5_tune$deviance.mean),
    cv_deviance       = if (isTRUE(tune$tuned)) first_num(tune$cv$deviance.mean) else NA_real_,
    v5_cv_correlation = first_num(v5_tune$correlation.mean),
    cv_correlation    = if (isTRUE(tune$tuned)) first_num(tune$cv$correlation.mean) else NA_real_,
    tune_minutes = round(unname((proc.time() - t0)[3]) / 60, 1))
  print(record)

  save_atomic(function(f) saveRDS(list(record = record, vars = vars_fit, lr = tune$lr, trees = tune$trees,
                                       contributions = tune$contributions), f),
              tune_path(species, bcr))
  message(Sys.time(), " | wrote ", tune_path(species, bcr))
}


# ------------------------------------------------------------------
# STEP fit, part 1: 06.Bootstrap.R's brt_boot() for bootstraps 1-32 with the tuned settings

if (step == "fit") {
  if (!file.exists(tune_path(species, bcr))) stop(tune_path(species, bcr), " is missing: its tune task failed")
  tn <- readRDS(tune_path(species, bcr))
  if (tn$record$unaffected) message(Sys.time(), " | unaffected BCR: aligned = V5, nothing to fit")
}
fit_needed <- step == "fit" && !isTRUE(tn$record$unaffected)

if (fit_needed && !file.exists(fit_path(species, bcr))) {
  suppressPackageStartupMessages({ library(dplyr); library(Matrix); library(gbm) })
  d <- new.env(); load(data_f, envir = d)
  message(Sys.time(), " | loaded ", data_f, "; ", tn$trees, " trees, shrinkage ", tn$lr, ", ", length(tn$vars), " variables")

  # brt_boot() steps 6-11 (verbatim except the offsets)
  inputs <- lapply(seq_len(n_boot), function(i) {
    ids    <- boot_ids(d, bcr, i)
    bird.i <- d$bird[as.character(ids), species]
    cov.i  <- d$cov[d$cov$id %in% ids, colnames(d$cov) %in% tn$vars]
    year.i <- d$visit[d$visit$id %in% ids, "year"]
    dat.i  <- cbind(bird.i, year.i, cov.i) |>
      dplyr::rename(count = bird.i)
    off.i  <- boot_offsets(d, ids, species)
    check_order(d, ids, i)
    if (!identical(names(dat.i)[-1], tn$vars)) stop("bootstrap ", i, ": training columns differ from the tuned variables")
    if (anyNA(off.i) || length(off.i) != nrow(dat.i)) stop("bootstrap ", i, ": offsets do not cover its surveys")
    list(dat = dat.i, off = off.i)
  })
  rm(d); invisible(gc())

  # brt_boot() steps 13-14 (verbatim fit call)
  fit_one <- function(dat.i, off.i, i) {
    t0 <- proc.time()
    set.seed(i)
    b.i <- gbm::gbm(dat.i$count ~ . + offset(off.i),
                    data = dat.i[, -1],
                    n.trees = tn$trees,
                    interaction.depth = 3,
                    shrinkage = tn$lr,
                    distribution = "poisson",
                    keep.data = FALSE,
                    n.cores = 1)
    attr(b.i, "bcr")     <- bcr
    attr(b.i, "spp")     <- species
    attr(b.i, "time")    <- (proc.time() - t0)[3]
    attr(b.i, "n")       <- nrow(dat.i)
    attr(b.i, "ncount")  <- sum(dat.i$count > 0)
    attr(b.i, "offsets") <- offsets_mode
    b.i
  }
  message(Sys.time(), " | fitting ", n_boot, " bootstraps on ", n_cores, " core(s)")
  b.list <- parallel::mclapply(seq_len(n_boot), function(i) fit_one(inputs[[i]]$dat, inputs[[i]]$off, i),
                               mc.cores = n_cores, mc.preschedule = FALSE)
  check_workers(b.list, paste(species, bcr, "fit"))
  rm(inputs); invisible(gc())

  if (offsets_mode == "v5") {
    stored <- load_blist(stored_path(species, bcr))
    same <- vapply(seq_len(n_boot), function(i) !is.null(stored[[i]]) && identical(b.list[[i]]$trees, stored[[i]]$trees) &&
                     identical(b.list[[i]]$c.split, stored[[i]]$c.split), logical(1L))
    message(Sys.time(), " | trees identical to V5's stored bootstraps: ", sum(same), " of ", n_boot)
    rm(stored); invisible(gc())
  }

  save_atomic(function(f) save(b.list, file = f), fit_path(species, bcr))
  message(Sys.time(), " | wrote ", fit_path(species, bcr))
  rm(b.list); invisible(gc())
}


# ------------------------------------------------------------------
# STEP fit, part 2: 2020 density on V5's cells, V5's truncation (densmax, then q99 from this
# refit's own mean), weight.tif, birds per bootstrap; V5's production stack summed the same way

if (fit_needed && !file.exists(res_path(species, bcr))) {
  suppressPackageStartupMessages({ library(terra); library(gbm) })
  b.list <- load_blist(fit_path(species, bcr))
  if (length(b.list) != n_boot || !identical(attr(b.list[[1]], "bcr"), bcr) ||
      !identical(attr(b.list[[1]], "offsets"), offsets_mode))
    stop(fit_path(species, bcr), " does not hold ", n_boot, " ", offsets_mode, " fits for ", bcr)

  terra::terraOptions(tempdir = Sys.getenv("SLURM_TMPDIR", unset = tempdir()))
  load(file.path(prod_dir, "data/raw_data/SpeciesPredictionTruncationValues.Rdata"))   # q.out
  source(file.path(prod_dir, "Rscripts/12B_v5_truncate.R"))                           # v5_truncate()
  source(file.path(prod_dir, "Rscripts/12F_predict_species_all_coalitions.R"))        # as_model_factors()
  source(file.path(prod_dir, "Rscripts/12G_gbm_tree_walk.R"))
  Rcpp::sourceCpp(file.path(prod_dir, "Rscripts/12G_gbm_tree_walk.cpp"))
  densmax <- q.out$densmax[q.out$spp == species]
  if (length(densmax) != 1L || !is.finite(densmax)) stop("no usable densmax for ", species)

  stack_obs <- terra::rast(file.path(nm_root, "gis/stacks", paste0(bcr, "_", year, ".tif")))
  v5_raw    <- terra::rast(file.path(nm_root, "output/07_predictions", species,
                                     paste0(species, "_", bcr, "_", year, ".tif")))
  if (!isTRUE(terra::compareGeom(v5_raw, stack_obs, stopOnError = FALSE)) || terra::nlyr(v5_raw) < n_boot)
    stop("V5's raw prediction is not on the ", bcr, " stack grid or has fewer than ", n_boot, " layers")

  # V5's raw predictions pick the cells; the covariates come from the 2020 stack
  E     <- terra::values(v5_raw[[seq_len(n_boot)]], mat = TRUE)
  cells <- which(rowSums(!is.na(E)) > 0L)
  E     <- E[cells, , drop = FALSE]
  vars  <- unique(unlist(lapply(b.list, `[[`, "var.names")))
  if (length(setdiff(vars, names(stack_obs))))
    stop("model variables missing from the stack: ", paste(setdiff(vars, names(stack_obs)), collapse = ", "))
  X <- terra::values(stack_obs[[vars]], mat = TRUE)[cells, , drop = FALSE]
  X[is.nan(X)] <- NA_real_                       # gbm sends only NA_real_ down its missing branch
  X <- as.data.frame(X, check.names = FALSE)
  cat_vars <- intersect(vars, categorical_responses)

  chunks <- split(seq_along(cells), ceiling(seq_along(cells) / 250000L))
  message(Sys.time(), " | predicting ", length(cells), " cells x ", n_boot, " bootstraps")
  raw <- parallel::mclapply(seq_len(n_boot), function(i) {
    m <- b.list[[i]]
    p <- rep(NA_real_, length(cells))
    for (j in seq_along(chunks)) {
      r <- chunks[[j]][!is.na(E[chunks[[j]], i])]
      if (length(r) == 0L) next
      Xf <- as_model_factors(X[r, , drop = FALSE], m, intersect(m$var.names, cat_vars))
      D  <- gbm_design(m, Xf)
      if (j == 1L) gbm_check_fast(m, Xf, D, label = paste(species, bcr, offsets_mode, "bootstrap", i))
      p[r] <- gbm_predict_design(m, D)
      rm(Xf, D); invisible(gc(full = FALSE))
    }
    p
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  check_workers(raw, paste(species, bcr, "prediction"))
  P <- do.call(cbind, raw); rm(raw, X, b.list); invisible(gc())

  # raw (untruncated) density summed over V5's cells, refit / V5 (1 in OFFSETS=v5)
  raw_ratio <- vapply(seq_len(n_boot), function(i) {
    ok <- !is.na(E[, i]); sum(P[ok, i], na.rm = TRUE) / sum(E[ok, i])
  }, numeric(1L))

  r_raw <- terra::rast(v5_raw, nlyrs = n_boot)
  vals  <- matrix(NA_real_, terra::ncell(r_raw), n_boot)
  vals[cells, ] <- P
  terra::values(r_raw) <- vals
  rm(vals, P, E, stack_obs); invisible(gc())
  tr <- v5_truncate(r_raw, spp = species, bcr = bcr, densmax = densmax,
                    q99 = NULL, project_to = NULL, apply_masks = FALSE)
  if (is.null(tr)) stop("all-NA bootstrap mean, no q99")

  w      <- read_weight(species, bcr, v5_raw)
  pop    <- birds(tr$stack, w)
  pop_v5 <- birds(terra::rast(obs_path(species, bcr)), w)
  q99_v5 <- tryCatch(readRDS(file.path(pred_dir, species, "truncation_params.rds"))[[paste(bcr, year, sep = "_")]]$q99,
                     error = function(e) NA_real_)
  message(Sys.time(), " | ", species, " ", bcr, ": ", round(mean(pop)), " birds aligned vs ", round(mean(pop_v5)),
          " V5 (", sprintf("%+.2f", 100 * (mean(pop) / mean(pop_v5) - 1)), "%); q99 ", signif(tr$q99, 6),
          " vs ", signif(q99_v5, 6))

  save_atomic(function(f) saveRDS(list(species = species, bcr = bcr, year = year, offsets = offsets_mode,
                                       densmax = densmax, q99 = tr$q99, q99_v5 = q99_v5,
                                       population = pop, population_v5 = pop_v5,
                                       raw_sum_ratio_vs_v5 = raw_ratio), f),
              res_path(species, bcr))
  message(Sys.time(), " | wrote ", res_path(species, bcr))
}


# ------------------------------------------------------------------
# STEP summary

if (step == "summary") {
  tasks <- read.csv(task_f)
  dir.create(file.path(out_dir, "summary"), recursive = TRUE, showWarnings = FALSE)

  tf  <- tune_path(tasks$species, tasks$bcr)
  rf  <- res_path(tasks$species, tasks$bcr)
  tun <- do.call(rbind, lapply(tf[file.exists(tf)], function(f) readRDS(f)$record))
  pop <- do.call(rbind, lapply(rf[file.exists(rf)], function(f) {
    r <- readRDS(f)
    data.frame(species = r$species, bcr = r$bcr, boot = seq_along(r$population),
               birds_aligned = r$population, birds_v5 = r$population_v5)
  }))

  unaff   <- if (is.null(tun)) character(0) else paste(tun$species, tun$bcr)[tun$unaffected]
  missing <- !file.exists(rf) & !paste(tasks$species, tasks$bcr) %in% unaff
  if (any(missing)) message("MISSING results, tasks ", paste(tasks$task[missing], collapse = ","),
                            " (resubmit with ARRAY=<those>)")

  if (!is.null(tun)) write.csv(tun, file.path(out_dir, "summary/tuning_vs_v5.csv"), row.names = FALSE)
  if (!is.null(pop)) write.csv(pop, file.path(out_dir, "summary/population.csv"), row.names = FALSE)

  options(width = 220)
  if (!is.null(tun) && retune) {
    t2 <- tun[!tun$unaffected, ]
    cat("\n== re-tuned vs V5 (", nrow(t2), " species x BCR) ==\n", sep = "")
    cat("learning rate changed:", sum(t2$lr != t2$v5_lr, na.rm = TRUE),
        "| trees changed:", sum(t2$trees != t2$v5_trees, na.rm = TRUE),
        "| covariate set changed:", sum(nzchar(t2$vars_dropped) | nzchar(t2$vars_added)),
        "| failed tunes:", sum(!t2$tuned, na.rm = TRUE), "\n")
  }
  if (!is.null(pop)) {
    by_bcr <- aggregate(cbind(birds_aligned, birds_v5) ~ species + bcr, data = pop, FUN = mean)
    by_bcr$pct <- round(100 * (by_bcr$birds_aligned / by_bcr$birds_v5 - 1), 2)
    cat("\n== BCR population, mean of 32 bootstraps (birds) ==\n")
    print(by_bcr, row.names = FALSE)
  }
  message(Sys.time(), " | wrote ", file.path(out_dir, "summary"))
}
