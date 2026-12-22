# ---
# title: Impact Assessment: multinomial BART for one land-cover covariate (sourced by 07)
# author: Mannfred Boehm
# ---

# 08A calls this only when the training pixels hold at least two classes. fits all the training
# pixels and returns the modal class (kept for the metrics), 100 drawn classes per pixel as
# layers <b>_class_001..100 (what 12F uses), the metrics and the confusion table (09: PSIS-LOO
# on the training pixels, so none is held out)
deploy_mbart <- function(b, y, design, seed, subbasin_index, year, logp) {

  n_bf       <- nrow(design$backfill)
  class_lyrs <- paste0(b, "_class_", sprintf("%03d", seq_len(100L)))

  # mbart2 needs the classes numbered 1..K, so map the codes present to 1..K and back
  y_codes <- as.character(y)
  present <- sort(unique(y_codes), na.last = NA)
  present <- present[order(as.numeric(present))]
  y_int   <- match(y_codes, present)

  # one backfilled pixel: the modal class, and its classes drawn from the training shares
  if (n_bf == 1) {
    logp("[%s] single backfill pixel: skipped mbart()", b)
    probs  <- tabulate(y_int, length(present)) / length(y_int)
    layers <- list(present[which.max(probs)], max(probs), -sum(probs * log(pmax(probs, 1e-12))))
    names(layers) <- c(b, paste0(b, c("_maxprob", "_entropy")))
    set.seed(seed)
    draws <- replicate(100L, present[sample(length(present), 1L, prob = probs)], simplify = FALSE)
    return(list(backfill = layers[[b]], layers = c(layers, setNames(draws, class_lyrs))))
  }

  # latent probit draws are autocorrelated, hence keepevery = 10 (gbart keeps every draw)
  set.seed(seed)
  fit <- BART::mbart2(x.train    = as.matrix(design$train),
                      y.train    = y_int,
                      x.test     = as.matrix(design$backfill),
                      type       = "pbart",
                      k          = 3,
                      ntree      = 40L,
                      ndpost     = 500L,
                      nskip      = 150L,
                      keepevery  = 10L,
                      printevery = 350,
                      sparse     = TRUE)
  logp("mbart fit to [%s]", b)

  # class probabilities, [pixel x class]
  classes   <- present[fit$cats]
  prob_ecol <- matrix(fit$prob.test.mean, ncol = fit$K, byrow = TRUE)
  layers <- list(classes[max.col(prob_ecol, ties.method = "first")],
                 apply(prob_ecol, 1, max),
                 -rowSums(prob_ecol * log(pmax(prob_ecol, 1e-12))))
  names(layers) <- c(b, paste0(b, c("_maxprob", "_entropy")))

  # drawn classes, what 12F uses: in each of 100 posterior draws, each pixel's class is drawn
  # from that draw's class probabilities. the modal class would give every pixel its likeliest
  # class and erase minority classes (BOBO can13: mixed forest 65% vs 29% on nearby training
  # land). the probabilities are pnorm(z_k) normalised to sum to 1, not mbart2's prob.test, a
  # softmax meant for logits that roughly doubles rare classes on the probit scale (can13's
  # Level 6 subbasin 98, now part of subbasin 42: herbs 3.1% observed, 6.1% softmax, 3.2% probit)
  draw_idx <- sample(nrow(fit$yhat.test), 100L)
  for (d in seq_along(draw_idx)) {
    P  <- stats::pnorm(matrix(fit$yhat.test[draw_idx[d], ], ncol = fit$K, byrow = TRUE))
    cp <- P
    for (j in seq_len(fit$K)[-1L]) cp[, j] <- cp[, j - 1L] + P[, j]
    u  <- stats::runif(nrow(P)) * cp[, fit$K]
    layers[[class_lyrs[d]]] <- classes[pmin(1L + rowSums(cp < u), fit$K)]
  }

  top_var <- names(sort(colMeans(do.call(rbind, fit$varprob)), decreasing = TRUE))[1]
  res <- collect_metrics_mbart(fit, design$train, y_int, present, b, subbasin_index, year, top_var)

  list(backfill  = layers[[b]],
       layers    = layers,
       metrics   = list(res$metrics),
       confusion = list(res$confusion))
}
