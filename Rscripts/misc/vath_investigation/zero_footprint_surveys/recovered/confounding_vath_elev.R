# The colleague's check with elevation (dem_bc_1km.tif, elevatr) and a ClimateNA temperature
# (DD18_1km; V5's training ERA columns do not match the survey locations, era_check.R, so every
# ERA covariate is left out). VATH can10, V5 bootstrap 1, all 57,035 rows.
# Z = CanHF_1km zero bin, D = the rest, P = the 5,000 can10 footprint pixels.
# Matching: each Z survey to its 5 nearest D surveys in importance-weighted standardized distance
# over the model's continuous non-footprint, non-ERA covariates, among D within +-100 m elevation.
suppressPackageStartupMessages({library(FNN); library(ggplot2); library(patchwork)})
ia  <- "C:/Users/mannf/Drive/boreal_avian_modelling_project/ImpactAssessment"
out <- file.path(ia, "Rscripts/misc/vath_investigation/data/zero_footprint")
fig_dir <- file.path(ia, "Rscripts/misc/vath_investigation/zero_footprint_surveys/outputs")
options(width = 200)
r  <- readRDS(file.path(out, "confounding_vath.rds"))
tr <- readRDS(file.path(out, "refit/train_b1.rds")); px <- readRDS(file.path(out, "refit/pixels_can10.rds"))
el <- readRDS(file.path(out, "elev_vath_can10.rds"))
keep <- px$w > 0; stopifnot(sum(keep) == length(r$drop))
X <- tr$dat[, -1]; y <- tr$dat$count; Z <- r$Z; iZ <- which(Z); iD <- which(!Z)
P <- px$X_all[keep, ]; eT <- el$elev_tr; eP <- el$elev_px[keep]
dens <- y / exp(tr$off_aligned)
fpv <- c("CanHF_1km", "CanHF_5x5", "CCNL_1km", "canroad_1km", "canroad_5x5")
cont <- r$ri[r$ri$type == 0 & !r$ri$var %in% c(fpv, "year") & !grepl("^ERA", r$ri$var), ]
nas <- sapply(cont$var, function(v) max(mean(is.na(X[[v]])), mean(is.na(P[[v]]))))
dv <- cont$var[nas < 0.02]; wt <- cont$rel.inf[match(dv, cont$var)]; wt <- wt / sum(wt)
med <- sapply(dv, function(v) median(X[[v]], na.rm = TRUE)); sdv <- sapply(dv, function(v) sd(X[[v]], na.rm = TRUE))
stdz <- function(M, w = wt) { M <- as.matrix(M[, dv]); for (j in seq_along(dv)) { x <- M[, j]; x[is.na(x)] <- med[j]; M[, j] <- (x - med[j]) / sdv[j] * w[j] }; M }
SX <- stdz(X); SP <- stdz(P)
cat("matching covariates:", length(dv), "(no ERA), covering", round(sum(cont$rel.inf[cont$var %in% dv]), 1), "% of relative influence\n")
cat("matching weights (% of matching weight), PAS / DD18 / SCANFIprcC_5x5 / mTPI:", round(100 * wt[match(c("PAS_1km", "DD18_1km", "SCANFIprcC_5x5", "mTPI_1km"), dv)], 1),
    "| cor with elevation, training rows: PAS", round(cor(eT, X$PAS_1km, use = "complete"), 2), " DD18", round(cor(eT, X$DD18_1km, use = "complete"), 2),
    " conifer", round(cor(eT, X$SCANFIprcC_5x5, use = "complete"), 2), " AHM", round(cor(eT, X$AHM_1km, use = "complete"), 2), "\n")

# 1. Who: elevation and temperature by group
grp <- list(Z = list(e = eT[Z], X = X[Z, ]), D = list(e = eT[!Z], X = X[!Z, ]), P = list(e = eP, X = P))
f3 <- function(x) sprintf("%.0f [%.0f, %.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
sm <- function(a, b, s) round((mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / s, 2)
tabA <- rbind(
  data.frame(var = "elevation (m)", Z = f3(grp$Z$e), D = f3(grp$D$e), P = f3(grp$P$e), smd_Z_D = sm(grp$Z$e, grp$D$e, sd(eT)), smd_P_Z = sm(grp$P$e, grp$Z$e, sd(eT))),
  do.call(rbind, lapply(c("DD18_1km", "mTPI_1km", "SCANFIprcC_5x5", "PAS_1km"), function(v)
    data.frame(var = v, Z = f3(grp$Z$X[[v]]), D = f3(grp$D$X[[v]]), P = f3(grp$P$X[[v]]),
               smd_Z_D = sm(grp$Z$X[[v]], grp$D$X[[v]], sd(X[[v]], na.rm = TRUE)), smd_P_Z = sm(grp$P$X[[v]], grp$Z$X[[v]], sd(X[[v]], na.rm = TRUE))))))
cat("\nmedian [IQR]; SMD in training SDs:\n"); print(tabA, row.names = FALSE)

# 2. Per-pixel drop by pixel elevation, with the survey support at that elevation
br <- c(-Inf, 600, 900, 1200, 1500, Inf); lb <- c("< 600", "600-900", "900-1200", "1200-1500", "> 1500")
bP <- cut(eP, br, labels = lb); bT <- cut(eT, br, labels = lb)
tabE <- data.frame(elev_m = lb, pixels = as.vector(table(bP)), Z_surveys = as.vector(table(bT[Z])), D_surveys = as.vector(table(bT[!Z])),
                   Z_pct_of_rows = round(100 * as.vector(table(bT[Z]) / table(bT)), 2),
                   obs = round(as.vector(tapply(r$pobs * r$w, bP, mean)), 2), drop = round(as.vector(tapply(r$drop, bP, mean)), 2),
                   drop_pct = round(100 * as.vector(tapply(r$drop, bP, sum) / tapply(r$pobs * r$w, bP, sum)), 1))
cat("\nper-pixel drop (obs - d0, % of observed density) by pixel elevation, and training surveys at that elevation:\n"); print(tabE, row.names = FALSE)

# 3. Matched comparison
match_set <- function(z, pool, cal = 100, k = 5) {
  md <- matrix(NA_integer_, length(z), k)
  for (j in seq_along(z)) {
    cand <- pool[abs(eT[pool] - eT[z[j]]) <= cal]
    if (length(cand) < k) next
    dd <- colSums((t(SX[cand, , drop = FALSE]) - SX[z[j], ])^2)
    md[j, ] <- cand[order(dd)[1:k]]
  }
  md
}
ratio_ci <- function(z, md, lab, nb = 2000) {
  ok <- !is.na(md[, 1]); z <- z[ok]; md <- md[ok, , drop = FALSE]
  by_loc <- split(seq_along(z), tr$loc[z]); set.seed(11)
  b <- replicate(nb, { s <- unlist(by_loc[sample(length(by_loc), replace = TRUE)], use.names = FALSE); mean(dens[z[s]]) / mean(dens[md[s, ]]) })
  bal <- c(elev = (mean(eT[z]) - mean(eT[md])) / sd(eT),
           sapply(c("DD18_1km", "mTPI_1km", "SCANFIprcC_5x5", "PAS_1km", "AHM_1km"), function(v) (mean(X[[v]][z], na.rm = TRUE) - mean(X[[v]][md], na.rm = TRUE)) / sd(X[[v]], na.rm = TRUE)))
  data.frame(label = lab, n_rows = length(z), n_loc = length(by_loc), unmatched = sum(!ok),
             det_Z = round(100 * mean(y[z] > 0), 1), det_D = round(100 * mean(y[md] > 0), 1),
             ratio = mean(dens[z]) / mean(dens[md]), q05 = unname(quantile(b, .05)), q95 = unname(quantile(b, .95)),
             max_abs_smd = round(max(abs(bal)), 2), smd_elev = round(bal[["elev"]], 2), smd_DD18 = round(bal[["DD18_1km"]], 2))
}
md_free <- { nn <- get.knnx(SX[iD, ], SX[iZ, ], k = 5); matrix(iD[nn$nn.index], ncol = 5) }
md_cal  <- match_set(iZ, iD)
thirds  <- cut(eT[iZ], quantile(eT[iZ], 0:3 / 3), include.lowest = TRUE)
tl <- levels(thirds); tl_lab <- sprintf("%s elevation third (%s m)", c("Low", "Middle", "High"),
                                         sapply(split(eT[iZ], thirds), function(e) sprintf("%.0f-%.0f", min(e), max(e))))
atlas <- "British Columbia Breeding Bird Atlas (2008-2012)"
in_atlas <- tr$project == atlas
sub <- function(sel, lab) ratio_ci(iZ[sel], md_cal[sel, , drop = FALSE], lab)
iA <- iZ[in_atlas[iZ]]
R <- rbind(
  ratio_ci(iZ, md_free, "Habitat and climate only (no elevation)"),
  sub(rep(TRUE, length(iZ)), "Also within 100 m of elevation"),
  sub(thirds == tl[1], tl_lab[1]), sub(thirds == tl[2], tl_lab[2]), sub(thirds == tl[3], tl_lab[3]),
  sub(!grepl("BBS", tr$project[iZ]), "Without the 22 roadside BBS stops"),
  sub(tr$bcr_code[iZ] == 1, "Inside can10 only (no buffer)"),
  sub(r$Z5[iZ], "All five footprint covariates at 0"),
  ratio_ci(iA, match_set(iA, iD[in_atlas[iD]]), "Within the BC Breeding Bird Atlas"))
model_ratio <- sum(r$p0 * r$w) / sum(r$pobs * r$w)
cat("\nZ vs 5 nearest D (offset-corrected density ratio, 90% location bootstrap; SMDs after matching):\n")
print(transform(R, ratio = round(ratio, 2), q05 = round(q05, 2), q95 = round(q95, 2)), row.names = FALSE)
cat("model ratio d0 / observed over the footprint pixels:", round(model_ratio, 3), "\n")
write.csv(transform(R, model_ratio_d0_over_obs = model_ratio), file.path(fig_dir, "VATH_zero_footprint_matched_ratio.csv"), row.names = FALSE)
write.csv(tabE, file.path(fig_dir, "VATH_zero_footprint_drop_by_elevation.csv"), row.names = FALSE)

# Figure
ink <- "#0b0b0b"; ink2 <- "#52514e"; muted <- "#898781"; grid_c <- "#e1e0d9"; axis_c <- "#c3c2b7"; surf <- "#fcfcfb"
cols <- c("Zero-footprint surveys" = "#2a78d6", "Disturbed surveys" = "#eb6834", "Footprint pixels (can10)" = "#1baf7a")
th <- theme_minimal(base_size = 10) +
  theme(plot.background = element_rect(fill = surf, colour = NA), panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = grid_c, linewidth = 0.3), axis.line.x = element_line(colour = axis_c, linewidth = 0.4),
        text = element_text(colour = ink2), axis.text = element_text(colour = muted), plot.title = element_text(colour = ink, face = "bold", size = 11),
        strip.text = element_text(colour = ink, hjust = 0), legend.position = "top", legend.justification = "left",
        legend.text = element_text(colour = ink2), legend.title = element_blank())
vars <- c(elev = "Elevation (m)", DD18_1km = "Degree-days above 18 °C (warmer →)",
          mTPI_1km = "Topographic position (mTPI; < 0 = valley)", PAS_1km = "Precipitation as snow (mm)")
getv <- function(v, who) if (v == "elev") switch(who, Z = eT[Z], D = eT[!Z], P = eP) else switch(who, Z = X[[v]][Z], D = X[[v]][!Z], P = P[[v]])
long <- do.call(rbind, lapply(names(vars), function(v) rbind(
  data.frame(var = vars[[v]], group = "Zero-footprint surveys", x = getv(v, "Z")),
  data.frame(var = vars[[v]], group = "Disturbed surveys", x = getv(v, "D")),
  data.frame(var = vars[[v]], group = "Footprint pixels (can10)", x = getv(v, "P")))))
long$var <- factor(long$var, vars); long$group <- factor(long$group, names(cols))
lims <- do.call(rbind, lapply(split(long, long$var), function(d) data.frame(var = d$var[1], lo = quantile(d$x, .01, na.rm = TRUE),
                                                                           hi = quantile(d$x, if (d$var[1] == vars[["DD18_1km"]]) .95 else .99, na.rm = TRUE))))
long <- merge(long, lims, by = "var"); long <- long[!is.na(long$x) & long$x >= long$lo & long$x <= long$hi, ]
meds <- aggregate(x ~ var + group, long, median)
pA <- ggplot(long, aes(x, colour = group)) +
  geom_density(linewidth = 0.7, adjust = 1.2, key_glyph = "path") +
  geom_vline(data = meds, aes(xintercept = x, colour = group), linewidth = 0.4, linetype = "22", show.legend = FALSE) +
  facet_wrap(~ var, scales = "free", ncol = 2) +
  scale_colour_manual(values = cols) + labs(x = NULL, y = "Density", title = "A. Where the zero-footprint surveys are") +
  th + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())

R$label_n <- sprintf("%s\n%d surveys at %d locations", R$label, R$n_rows, R$n_loc)
R$label_n <- factor(R$label_n, rev(R$label_n))
blue <- cols[["Zero-footprint surveys"]]
pB <- ggplot(R, aes(ratio, label_n)) +
  geom_vline(xintercept = 1, colour = axis_c, linewidth = 0.5) +
  geom_vline(xintercept = model_ratio, colour = muted, linewidth = 0.5, linetype = "42") +
  annotate("text", x = model_ratio * 0.985, y = nrow(R) + 0.8, label = sprintf("Model: no footprint / observed = %.2f", model_ratio), hjust = 1, size = 3, colour = ink2) +
  annotate("text", x = 1.015, y = nrow(R) + 0.8, label = "Equal density", hjust = 0, size = 3, colour = muted) +
  geom_errorbar(aes(xmin = q05, xmax = q95), width = 0, linewidth = 0.7, colour = blue, orientation = "y") +
  geom_point(size = 2.6, colour = surf, fill = blue, shape = 21, stroke = 0.6) +
  geom_text(aes(x = q05, label = sprintf("%.2f", ratio)), hjust = 1.35, size = 3, colour = ink2) +
  scale_x_log10(breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25), limits = c(0.16, 1.45)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.3))) +
  labs(x = "VATH density at zero-footprint surveys / at matched disturbed surveys (log scale)", y = NULL,
       title = "B. Matched on habitat, climate and elevation, zero-footprint surveys have fewer thrushes") +
  th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink2, lineheight = 0.95))
p <- free(pA) / pB + plot_layout(heights = c(1.1, 1.25))
f <- file.path(fig_dir, "VATH_zero_footprint_surveys_can10.png")
ggsave(f, p, width = 9, height = 11, dpi = 200, bg = surf, device = ragg::agg_png)
cat("wrote", f, "\nDONE\n")
