# ---
# title: Impact Assessment: Gaussian BART for one continuous covariate (sourced by 07)
# author: Mannfred Boehm
# ---

# fits log1p(y) (so predictions stay positive) on all the training pixels with dbarts: 4 chains
# of 200 trees, each a burn-in of 3,000 sweeps then 5,000 sweeps of which every 50th is kept
# (400 draws). returns the posterior mean backfill (raw scale, for 08A's cascade), every 4th
# draw of each chain as layers <b>_draw_001..100 (log1p scale; what 12F uses) and the metrics
# (09): PSIS-LOO on the training pixels, so none is held out, and R-hat of the backfill. the
# metrics use all 400 draws: with 100, PSIS flagged about a third of the pixels as unreliable
# (subbasin 9), with 400 about a fifth.
# one chain per thread. the draws depend on the thread count as well as the seed, so it is
# fixed at 4 (07's .sh asks for 4 cores)
deploy_gbart <- function(b, y, design, seed, subbasin_index, year, logp) {

  y <- as.numeric(y)
  draw_names <- paste0(b, "_draw_", sprintf("%03d", seq_len(100L)))
  n_bf <- nrow(design$backfill)

  # two values or fewer (subbasin 17, SCANFIBalsamFir_5x5): the training mean everywhere
  if (length(unique(log1p(y))) <= 2) {
    logp("[%s] degenerate (≤2 unique values after log1p)", b)
    return(list(backfill = mean(y),
                layers   = setNames(rep(list(rep(log1p(mean(y)), n_bf)), 100L), draw_names)))
  }

  # one backfilled pixel: the training mean
  if (n_bf == 1) {
    logp("[%s] single backfill pixel: skipped bart2()", b)
    return(list(backfill = mean(y),
                layers   = setNames(rep(list(mean(log1p(y))), 100L), draw_names)))
  }

  fit <- dbarts::bart2(as.matrix(design$train), log1p(y), test = as.matrix(design$backfill),
                       n.trees          = 200L,
                       n.chains         = 4L,
                       n.threads        = 4L,
                       n.burn           = 3000L,
                       n.samples        = 5000L,   # sweeps per chain after burn-in
                       n.thin           = 50L,     # every 50th kept: 100 per chain
                       k                = 3,
                       power            = 2,
                       base             = 0.95,
                       sigest           = sd(log1p(y)),
                       sigdf            = 3,
                       sigquant         = 0.90,
                       keepTrainingFits = TRUE,    # for PSIS-LOO
                       keepTrees        = FALSE,
                       combineChains    = FALSE,   # [chain x draw x pixel], for R-hat
                       seed             = seed,
                       printEvery       = 10000L,  # bart2 divides it by n.thin, and stops below 1
                       verbose          = FALSE)
  logp("bart2 fit to [%s]", b)

  # yhat.* are [chain x draw x pixel], log1p scale. the layers: draws 4, 8, ..., 100 of each
  # chain, one per 200 sweeps. as.vector(sigma) runs in matrix(yhat.train, 400)'s row order
  f_layers <- matrix(fit$yhat.test[, seq(4L, 100L, by = 4L), , drop = FALSE], nrow = 100L)
  top_var  <- names(which.max(colSums(fit$varcount, dims = 2L)))
  metrics  <- collect_metrics_gbart(matrix(fit$yhat.train, nrow = 400L), as.vector(fit$sigma), y,
                                    rhat_backfill(fit$yhat.test), b, subbasin_index, year, top_var)

  list(backfill = colMeans(expm1(matrix(fit$yhat.test, nrow = 400L))),
       layers   = setNames(lapply(seq_len(100L), function(d) f_layers[d, ]), draw_names),
       metrics  = list(metrics))
}
