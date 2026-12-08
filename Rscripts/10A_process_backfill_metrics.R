# ---
# title: Impact Assessment: process and synthesize model metrics for 10B
# author: Mannfred Boehm
# created: December 15, 2025
# ---

# pools every subbasin's BART metrics and land-cover confusion tables (07); every metric is
# PSIS-LOO over the model's training pixels (09), so there is no holdout:
#   output_tables/{covariate}_confusion.xlsx
#   data/derived_data/rds_files/model_metrics/{continuous,categorical}_metrics.rds

library(openxlsx)
library(tidyverse)

ia_dir     <- getwd()
year       <- 2020
bart_dir   <- file.path(ia_dir, "data", "derived_data", "bart_models", year)
metric_dir <- file.path(ia_dir, "data", "derived_data", "rds_files", "model_metrics")
dir.create(metric_dir, recursive = TRUE, showWarnings = FALSE)

categorical_responses <- c("ABoVE_1km", "NLCD_1km", "MODISLCC_1km", "MODISLCC_5x5", "SCANFI_1km", "VLCE_1km")

n_sub <- nrow(terra::vect(file.path(ia_dir, "data", "raw_data", "hydrobasins_masked_merged_subset.gpkg")))
read_subbasins <- function(what) {
  lapply(seq_len(n_sub), function(i) readRDS(file.path(bart_dir, sprintf("subbasin_%d/subbasin_%d_%s.rds", i, i, what))))
}



# -------------------------------------------------------
# confusion matrices (every training pixel's class vs its LOO modal class), pooled over subbasins

confusion <- bind_rows(unlist(read_subbasins("confusion"), recursive = FALSE))

# one sheet per land-cover covariate: cells read "n (row %)", header row and column and the
# diagonal in bold
bold <- createStyle(textDecoration = "bold")

for (cov in unique(confusion$covariate)) {
  d    <- filter(confusion, covariate == cov)
  lvls <- sort(unique(c(d$actual, d$predicted)))
  cm   <- table(factor(d$actual, levels = lvls), factor(d$predicted, levels = lvls))
  acc  <- sweep(cm, 1, rowSums(cm), "/") * 100
  n    <- length(lvls)

  cells <- matrix(ifelse(cm == 0, "0", sprintf("%d (%.1f%%)", cm, acc)), n, n)
  combined <- data.frame(lvls, cells)
  colnames(combined) <- c("actual \\ predicted", lvls)

  wb <- createWorkbook()
  addWorksheet(wb, cov)
  writeData(wb, cov, combined, rowNames = FALSE)
  addStyle(wb, cov, bold, rows = 1, cols = seq_len(n + 1), gridExpand = TRUE)
  addStyle(wb, cov, bold, rows = seq(2, n + 1), cols = 1, gridExpand = TRUE)
  for (k in seq_len(n)) addStyle(wb, cov, bold, rows = k + 1, cols = k + 1)
  saveWorkbook(wb, file.path(ia_dir, "output_tables", paste0(cov, "_confusion.xlsx")), overwrite = TRUE)
}



# -------------------------------------------------------
# metrics, one row per model

metrics <- bind_rows(read_subbasins("metrics"))

continuous_metrics <-
  metrics |>
  filter(!covariate %in% categorical_responses) |>
  select(covariate, subbasin, year, n, rmse, mae, r2, coverage95, khat_bad, sigma,
         rhat_median, rhat_q95, rhat_mean, top_var)

categorical_metrics <-
  metrics |>
  filter(covariate %in% categorical_responses) |>
  select(covariate, subbasin, year, n, accuracy, mean_entropy, khat_bad, top_var)

saveRDS(continuous_metrics,  file.path(metric_dir, "continuous_metrics.rds"))
saveRDS(categorical_metrics, file.path(metric_dir, "categorical_metrics.rds"))



# -------------------------------------------------------
# the numbers to report: LOO R^2, 95% interval coverage and convergence (continuous), LOO
# accuracy (land cover), as medians and IQRs over models

continuous_metrics |>
  summarise(n_models          = n(),
            r2_median         = median(r2),
            r2_q25            = quantile(r2, 0.25),
            r2_q75            = quantile(r2, 0.75),
            prop_r2_above_0.7 = mean(r2 >= 0.7),
            coverage95_median = median(coverage95),
            khat_bad_median   = median(khat_bad),
            rhat_mean_median  = median(rhat_mean, na.rm = TRUE),
            prop_rhat_mean_above_1.1 = mean(rhat_mean > 1.1, na.rm = TRUE))

categorical_metrics |>
  group_by(covariate) |>
  summarise(n_models        = n(),
            accuracy_median = median(accuracy),
            accuracy_q25    = quantile(accuracy, 0.25),
            accuracy_q75    = quantile(accuracy, 0.75),
            .groups = "drop")



# -------------------------------------------------------
# continuous covariates: RMSE/MAE

# RMSE/MAE among the models with R^2 >= 0.7
continuous_metrics |>
  filter(r2 >= 0.7) |>
  summarise(n_total = n(), mean_ratio = mean(rmse / mae), sd_ratio = sd(rmse / mae))

p_rmse_mae <-
  continuous_metrics |>
  mutate(ratio = rmse / mae) |>
  ggplot(aes(x = ratio)) +
  geom_histogram(binwidth = 0.05, fill = "#69b3a2", color = "#69b3a2", alpha = 1) +
  geom_vline(aes(xintercept = mean(ratio, na.rm = TRUE))) +
  geom_vline(aes(xintercept = mean(ratio, na.rm = TRUE) - sd(ratio, na.rm = TRUE)), linetype = "dotted") +
  geom_vline(aes(xintercept = mean(ratio, na.rm = TRUE) + sd(ratio, na.rm = TRUE)), linetype = "dotted") +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0), breaks = 0:11, limits = c(0.7, 11)) +
  labs(x = "RMSE/MAE") +
  theme_classic()

ggsave(file.path(ia_dir, "output_figures", "rmse_mae_ratio.png"), p_rmse_mae, width = 8, height = 5)
