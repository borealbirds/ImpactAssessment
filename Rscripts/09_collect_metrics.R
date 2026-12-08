# ---
# title: Impact Assessment: BART metrics, one row per model (sourced by 07)
# author: Mannfred Boehm
# ---

# every metric is PSIS-LOO (Vehtari, Gelman & Gabry 2017, Stat Comput 27:1413) over all the
# training pixels: each pixel's leave-one-out predictive comes from the kept draws, reweighted by
# Pareto-smoothed importance sampling, so no pixel is held out and nothing is refitted.
# khat_bad: share of pixels whose Pareto k exceeds loo's limit for the number of draws (0.62 for
# gbart's 400, 0.63 for mbart's 500), where the LOO estimate is unreliable and leans towards
# the in-sample fit

khat_limit <- function(n_draws) min(1 - 1 / log10(n_draws), 0.7)


# gbart. f is [draw x pixel] on the log1p scale, sigma one per draw in f's row order, y raw.
# rmse, mae and r2 compare y with its LOO posterior mean, raw scale. coverage95: share of
# pixels inside their 95% LOO predictive interval (LOO-PIT, each draw with its own sigma).
# sigma: posterior mean residual SD, log1p scale. rhat from rhat_backfill()
collect_metrics_gbart <- function(f, sigma, y, rhat, covariate, subbasin, year, top_var) {

  z  <- (matrix(log1p(y), nrow(f), ncol(f), byrow = TRUE) - f) / sigma   # sigma recycles down each column
  ps <- suppressWarnings(loo::psis(-(stats::dnorm(z, log = TRUE) - log(sigma)), r_eff = 1, cores = 1))
  w  <- stats::weights(ps, log = FALSE, normalize = TRUE)

  pred <- colSums(w * expm1(f))
  pit  <- colSums(w * stats::pnorm(z))

  data.frame(covariate   = covariate,
             subbasin    = subbasin,
             year        = year,
             n           = length(y),
             rmse        = sqrt(mean((y - pred)^2)),
             mae         = mean(abs(y - pred)),
             r2          = 1 - sum((y - pred)^2) / sum((y - mean(y))^2),
             coverage95  = mean(pit >= 0.025 & pit <= 0.975),
             khat_bad    = mean(loo::pareto_k_values(ps) > khat_limit(nrow(f))),
             sigma       = mean(sigma),
             rhat_median = rhat[["median"]],
             rhat_q95    = rhat[["q95"]],
             rhat_mean   = rhat[["mean"]],
             top_var     = top_var)
}


# R-hat (rank-normalised split R-hat, posterior::rhat) of a backfill, f [chain x draw x pixel]:
# per pixel over up to 500 evenly spaced backfilled pixels (median, 95th percentile), and of the
# subbasin's mean backfill on the raw scale, the quantity that adds up in the bird totals
rhat_backfill <- function(f) {
  px <- unique(round(seq(1, dim(f)[3], length.out = min(500L, dim(f)[3]))))
  r  <- vapply(px, function(j) posterior::rhat(t(f[, , j])), numeric(1))
  c(median = stats::median(r, na.rm = TRUE),
    q95    = unname(stats::quantile(r, 0.95, na.rm = TRUE)),
    mean   = posterior::rhat(t(rowMeans(expm1(f), dims = 2L))))
}


# mbart. a draw's class probabilities are pnorm(z) / sum(pnorm(z)), as 08B draws the classes.
# accuracy: share of pixels whose LOO modal class is their class; mean_entropy of the LOO class
# probabilities. predicted in blocks of rows: [draw x pixel*class] for a whole large subbasin
# does not fit in memory. returns the metrics row and the confusion table (every training
# pixel's class and its LOO modal class). X: the training design; y_int: classes as 1..K
collect_metrics_mbart <- function(fit, X, y_int, present, covariate, subbasin, year, top_var, block = 5000L) {

  X <- as.matrix(X[, colnames(fit$varprob[[1]]), drop = FALSE])
  K <- fit$K
  n <- nrow(X)
  loo_prob <- matrix(NA_real_, n, K)
  k_hat    <- numeric(n)

  for (start in seq(1L, n, by = block)) {
    rows <- start:min(n, start + block - 1L)
    at   <- (seq_along(rows) - 1L) * K                       # each pixel's columns: at + class
    Z    <- predict(fit, newdata = X[rows, , drop = FALSE])$yhat.test
    Pn   <- stats::pnorm(Z)
    tot  <- pmax(Reduce(`+`, lapply(seq_len(K), function(cl) Pn[, at + cl, drop = FALSE])), .Machine$double.xmin)
    ll   <- stats::pnorm(Z[, at + y_int[rows], drop = FALSE], log.p = TRUE) - log(tot)   # finite where pnorm underflows
    ps   <- suppressWarnings(loo::psis(-ll, r_eff = 1, cores = 1))
    w    <- stats::weights(ps, log = FALSE, normalize = TRUE)
    for (cl in seq_len(K)) loo_prob[rows, cl] <- colSums(w * Pn[, at + cl, drop = FALSE] / tot)
    k_hat[rows] <- loo::pareto_k_values(ps)
    n_draws <- nrow(Pn)
    rm(Z, Pn, tot, ll, ps, w)
  }

  pred_class <- max.col(loo_prob, ties.method = "first")
  list(metrics   = data.frame(covariate    = covariate,
                              subbasin     = subbasin,
                              year         = year,
                              n            = n,
                              accuracy     = mean(pred_class == y_int),
                              mean_entropy = mean(-rowSums(loo_prob * log(pmax(loo_prob, 1e-12)))),
                              khat_bad     = mean(k_hat > khat_limit(n_draws)),
                              top_var      = top_var),
       confusion = data.frame(covariate = covariate,
                              subbasin  = subbasin,
                              actual    = present[y_int],
                              predicted = present[pred_class],
                              stringsAsFactors = FALSE))
}
