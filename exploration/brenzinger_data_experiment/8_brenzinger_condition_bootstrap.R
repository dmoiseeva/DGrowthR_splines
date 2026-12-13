# 1. Load one paired score per condition for each metric.
out <- "brenzinger_replicate_results"
scores <- read.csv(file.path(out, "condition_paired_scores.csv"))
n <- nrow(scores)
stopifnot(n == 20, !anyNA(scores$condition), !anyDuplicated(scores$condition))
delta <- cbind(MAE = scores$MAE_SS - scores$MAE_GP,
               RMSE = scores$RMSE_SS - scores$RMSE_GP)
stopifnot(all(is.finite(delta)))

# 2. Draw 20 conditions with replacement and use the same draw for both metrics.
set.seed(2024)
B <- 100000L
boot_means <- replicate(B, {
  draw <- sample.int(n, size = n, replace = TRUE)
  colMeans(delta[draw, , drop = FALSE])
})

# 3. Take the 2.5th and 97.5th percentiles for each mean difference.
limits <- t(apply(boot_means, 1, quantile, probs = c(0.025, 0.975), names = FALSE))
result <- data.frame(metric = colnames(delta), mean_difference = colMeans(delta),
                     lower_95 = limits[, 1], upper_95 = limits[, 2])
print(result, row.names = FALSE, digits = 8)
write.csv(result, file.path(out, "condition_bootstrap_ci.csv"), row.names = FALSE)
