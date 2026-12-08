# ---
# title: Impact Assessment: inspect model metrics from 10A
# author: Mannfred Boehm
# created: December 19, 2025
# ---

# every metric is PSIS-LOO over the model's training pixels (09); n is that model's training
# pixels

library(tidyverse)

ia_dir     <- getwd()
metric_dir <- file.path(ia_dir, "data", "derived_data", "rds_files", "model_metrics")

continuous_metrics  <- readRDS(file.path(metric_dir, "continuous_metrics.rds"))
categorical_metrics <- readRDS(file.path(metric_dir, "categorical_metrics.rds"))

three_cols <- function(d) rep_len(c("#999999", "#E69F00", "#56B4E9"), n_distinct(d$covariate))



# -------------------------------------------------------
# continuous covariates: LOO R^2 by covariate

continuous_metrics |>
  mutate(covariate = reorder(covariate, r2, FUN = median, na.rm = TRUE, decreasing = TRUE)) |>
  ggplot(aes(x = covariate, y = r2, fill = covariate, colour = covariate)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.2, lwd = 0.3) +
  geom_jitter(width = 0.2, alpha = 0.2, size = 1, shape = 16) +
  scale_fill_manual(values = three_cols(continuous_metrics)) +
  scale_colour_manual(values = three_cols(continuous_metrics)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "landscape feature", y = bquote("coefficient of determination"~(R^2))) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 70, hjust = 1), legend.position = "none")



# -------------------------------------------------------
# categorical covariates: LOO accuracy

categorical_metrics |>
  group_by(covariate) |>
  summarise(mean_accuracy = mean(accuracy, na.rm = TRUE),
            sd_accuracy   = sd(accuracy, na.rm = TRUE),
            n             = n(),
            .groups = "drop")



# -------------------------------------------------------
# is accuracy correlated with the size of the training set?

for (cov in unique(categorical_metrics$covariate)) {
  d <- filter(categorical_metrics, covariate == cov)
  print(ggplot(d, aes(x = n, y = accuracy)) + geom_point() + labs(x = "training pixels", title = cov) + theme_classic())
  print(summary(lm(accuracy ~ n, data = d)))
}
