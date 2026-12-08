# Colleague's check, VATH can10, V5 bootstrap 1: do the zero-footprint training surveys differ
# from the disturbed ones in the model's other covariates, do they resemble the footprint pixels
# we predict at, and is the per-pixel drop at zero footprint larger where they do not?
# Z = training rows on 0's side of every CanHF_1km split (bootstrap 1's model); D = the rest;
# P = figure_footprint_scaling.R's 5,000 can10 footprint pixels (w > 0).
suppressPackageStartupMessages({library(gbm); library(FNN)})
ia  <- "C:/Users/mannf/Drive/boreal_avian_modelling_project/ImpactAssessment"
out <- file.path(ia, "Rscripts/misc/vath_investigation/data/zero_footprint")
options(width = 220)
sp  <- "VATH"
fpv <- c("CanHF_1km", "CanHF_5x5", "CCNL_1km", "canroad_1km", "canroad_5x5")
categorical_responses <- c("ABoVE_1km", "NLCD_1km", "MODISLCC_1km", "MODISLCC_5x5", "SCANFI_1km", "VLCE_1km")
cc <- FALSE; local <- TRUE; ia_dir <- ia
source(file.path(ia, "Rscripts", "12F_predict_species_all_coalitions.R"))
source(file.path(ia, "Rscripts", "12G_gbm_tree_walk.R"))
Rcpp::sourceCpp(file.path(ia, "Rscripts", "12G_gbm_tree_walk.cpp"))
load(file.path(ia, "data", "raw_data", "SpeciesPredictionTruncationValues.Rdata"))
densmax <- q.out$densmax[q.out$spp == sp]

tr <- readRDS(file.path(out, "refit/train_b1.rds"))
px <- readRDS(file.path(out, "refit/pixels_can10.rds"))
m  <- readRDS(file.path(out, "refit/v5_b1.rds"))
hs <- readRDS(file.path(out, "zero_fp_allsplits_VATH_can10.rds"))[[1]]
keep <- px$w > 0
X <- tr$dat[, -1]; y <- tr$dat$count
P <- as.data.frame(px$X_all[keep, m$var.names, drop = FALSE])

zero_bin <- function(x, s) !is.na(x) & x >= max(c(-Inf, s[s <= 0])) & x < min(c(Inf, s[s > 0]))
Z  <- zero_bin(X$CanHF_1km, hs$CanHF_1km)
Z5 <- Reduce(`&`, lapply(fpv, function(v) zero_bin(X[[v]], hs[[v]])))
cat("training rows", nrow(X), "| Z (CanHF_1km zero bin)", sum(Z), "| all five zero", sum(Z5),
    "| footprint pixels", nrow(P), "| pixels in CanHF_1km zero bin", sum(zero_bin(P$CanHF_1km, hs$CanHF_1km)), "\n")
cat("VATH detected (count > 0): Z", round(100 * mean(y[Z] > 0), 1), "% | D", round(100 * mean(y[!Z] > 0), 1), "%\n")

ri <- summary(m, plotit = FALSE, method = relative.influence)
ri$type <- m$var.type[match(ri$var, m$var.names)]
cont <- ri[ri$type == 0 & !ri$var %in% c(fpv, "year"), ]
cat("\nall model covariates by relative influence:\n"); print(ri, row.names = FALSE)
top <- head(cont$var, 12)
show <- unique(c(top, "mTPI_1km", grep("elev|dem|slope|TRI|TPI", m$var.names, value = TRUE, ignore.case = TRUE)))
show <- setdiff(show, fpv)

na_share <- sapply(cont$var, function(v) c(train = mean(is.na(X[[v]])), pix = mean(is.na(P[[v]]))))
cat("\nNA share of continuous non-footprint covariates (train, pixels):\n"); print(round(t(na_share), 3))

wq <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
smd <- function(a, b) (mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / sd(X_all_v, na.rm = TRUE)
tab <- do.call(rbind, lapply(show, function(v) {
  X_all_v <<- X[[v]]
  f <- function(x) sprintf("%.3g [%.3g, %.3g]", wq(x, .5), wq(x, .25), wq(x, .75))
  data.frame(var = v, rel_inf = round(ri$rel.inf[ri$var == v], 2),
             Z = f(X[[v]][Z]), D = f(X[[v]][!Z]), P = f(P[[v]]),
             smd_Z_vs_D = round(smd(X[[v]][Z], X[[v]][!Z]), 2),
             smd_P_vs_D = round(smd(P[[v]], X[[v]][!Z]), 2),
             smd_P_vs_Z = round(smd(P[[v]], X[[v]][Z]), 2))
}))
cat("\nmedian [IQR] per group; SMD = difference in means / training SD:\n"); print(tab, row.names = FALSE)

# Multivariate: importance-weighted standardized distance (Meyer & Pebesma 2021) over the
# continuous non-footprint covariates with < 2% NA in both sets (NA -> training median)
dv  <- cont$var[na_share["train", cont$var] < 0.02 & na_share["pix", cont$var] < 0.02]
wt  <- cont$rel.inf[match(dv, cont$var)]; wt <- wt / sum(wt)
med <- sapply(dv, function(v) median(X[[v]], na.rm = TRUE)); sdv <- sapply(dv, function(v) sd(X[[v]], na.rm = TRUE))
stdz <- function(M) { M <- as.matrix(M[, dv]); for (j in seq_along(dv)) { x <- M[, j]; x[is.na(x)] <- med[j]; M[, j] <- (x - med[j]) / sdv[j] * wt[j] }; M }
SX <- stdz(X); SP <- stdz(P)
cat("\ndistance covariates:", length(dv), "of", nrow(cont), "continuous non-footprint, covering",
    round(sum(cont$rel.inf[cont$var %in% dv]), 1), "% of relative influence\n")
dZ <- get.knnx(SX[Z, ], SP, k = 1)$nn.dist[, 1]
set.seed(7)
dDs <- sapply(1:25, function(r) get.knnx(SX[sample(which(!Z), sum(Z)), ], SP, k = 1)$nn.dist[, 1])
dD  <- apply(dDs, 1, median)
# within-training reference: each Z survey's nearest other Z survey; each D survey (sample) to a same-size D draw
dZZ <- get.knnx(SX[Z, ], SX[Z, ], k = 2)$nn.dist[, 2]
cat("per footprint pixel, distance to nearest zero-footprint survey vs nearest of 717 random disturbed surveys (median of 25 draws):\n")
cat("  median dZ", signif(median(dZ), 3), "| median dD", signif(median(dD), 3), "| median ratio dZ/dD", signif(median(dZ / dD), 3),
    "| share of pixels with dZ > dD", round(mean(dZ > dD), 3), "\n")
cat("  reference: zero-footprint surveys to their nearest other zero-footprint survey, median", signif(median(dZZ), 3),
    "| 95th pct", signif(quantile(dZZ, .95), 3), "| pixels beyond that 95th pct:", round(mean(dZ > quantile(dZZ, .95)), 3), "\n")

# Per-pixel drop at zero footprint (all five at 0; the figure's s = 0), V5 bootstrap 1
Xf <- as_model_factors(P, m, intersect(m$var.names, categorical_responses))
Dm <- gbm_design(m, Xf); gbm_check_fast(m, Xf, Dm, label = "v5_b1")
D0 <- Dm; D0[, intersect(fpv, m$var.names)] <- 0
pobs <- pmin(gbm_predict_design(m, Dm), densmax) * 100
p0   <- pmin(gbm_predict_design(m, D0), densmax) * 100
wk   <- px$w[keep]
drop <- (pobs - p0) * wk
cat("\nper-pixel direct part (obs - d0, birds/km2 weighted): mean", signif(mean(drop), 3),
    "| direct over can10's footprint", round(sum(drop) / px$n_cells * px$n_fp), "\n")
bins <- cut(dZ, quantile(dZ, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5))
bt <- data.frame(bin = levels(bins), dZ_range = tapply(dZ, bins, function(x) sprintf("%.3g-%.3g", min(x), max(x))),
                 n = as.vector(table(bins)), obs = round(tapply(pobs * wk, bins, mean), 2), at0 = round(tapply(p0 * wk, bins, mean), 2),
                 drop = round(tapply(drop, bins, mean), 2), share_of_direct = round(100 * tapply(drop, bins, sum) / sum(drop), 1),
                 dZ_over_dD = round(tapply(dZ / dD, bins, median), 2))
cat("per-pixel drop by quintile of distance to the nearest zero-footprint survey:\n"); print(bt, row.names = FALSE)
cat("Spearman(dZ, drop)", round(cor(dZ, drop, method = "spearman"), 3), "| Spearman(dZ/dD, drop)", round(cor(dZ / dD, drop, method = "spearman"), 3), "\n")

saveRDS(list(tab = tab, bt = bt, show = show, top = top, dv = dv, wt = wt, Z = Z, Z5 = Z5,
             Xs = X[, unique(c(show, "CanHF_1km"))], Ps = P[, unique(c(show, "CanHF_1km"))],
             dZ = dZ, dD = dD, dZZ = dZZ, pobs = pobs, p0 = p0, w = wk, drop = drop, ri = ri),
        file.path(out, "confounding_vath.rds"))
cat("DONE\n")
