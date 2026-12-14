# Load shared paths relative to the RStudio project.
source(file.path(rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj")),
                 "exploration", "brenzinger_data_experiment", "paths.R"),
       local = TRUE)

# 1. Match the predictions from the same held-out replicate and time.
library(ggplot2)
out <- replicate_dir
pred <- read.csv(file.path(out, "replicate_holdout_predictions.csv"))
keys <- c("condition", "held_id", "hours")
gp <- subset(pred, method == "GP")
ss <- subset(pred, method == "ss")
stopifnot(!anyDuplicated(gp[keys]), !anyDuplicated(ss[keys]))
paired <- merge(gp, ss, by = keys, suffixes = c("_gp", "_ss"))
stopifnot(nrow(paired) == 1200, nrow(gp) == nrow(paired), nrow(ss) == nrow(paired),
          all(paired$observed_gp == paired$observed_ss), all(table(paired$held_id) == 20))
paired$gp <- paired$predicted_gp - paired$observed_gp
paired$ss <- paired$predicted_ss - paired$observed_ss

# 2. Pool all 60 held-out errors per condition, including time zero.
rows <- list()
for (id in unique(paired$condition)) {
  d <- paired[paired$condition == id, ]
  stopifnot(nrow(d) == 60, length(unique(d$held_id)) == 3)
  rows[[id]] <- data.frame(condition = id,
                           MAE_GP = mean(abs(d$gp)), MAE_SS = mean(abs(d$ss)),
                           RMSE_GP = sqrt(mean(d$gp^2)), RMSE_SS = sqrt(mean(d$ss^2)))
}
scores <- do.call(rbind, rows)
scores$delta_MAE <- scores$MAE_SS - scores$MAE_GP
scores$delta_RMSE <- scores$RMSE_SS - scores$RMSE_GP
scores <- scores[order(scores$delta_MAE), ]
stopifnot(nrow(scores) == 20, all(is.finite(as.matrix(scores[-1]))))
write.csv(scores, file.path(out, "condition_paired_scores.csv"), row.names = FALSE)

# 3. Plot paired differences on shared axes in the same condition order.
p <- data.frame(condition = rep(scores$condition, 2),
                metric = rep(c("MAE", "RMSE"), each = nrow(scores)),
                difference = c(scores$delta_MAE, scores$delta_RMSE))
p$condition <- factor(p$condition, levels = rev(scores$condition))
g <- ggplot(p, aes(difference, condition)) +
  geom_vline(xintercept = 0, colour = "grey40", linetype = 2) +
  geom_segment(aes(x = 0, xend = difference, yend = condition), colour = "grey70") +
  geom_point(size = 2.7, colour = "#17637A") +
  facet_wrap(~metric, nrow = 1) +
  labs(title = "Prediction errors on held-out replicates",
       subtitle = "Left of zero: smoothing spline has lower error. Right of zero: GP has lower error.",
       x = "Smoothing spline minus GP (baseline-corrected log OD)", y = NULL) +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(file.path(out, "condition_paired_differences.png"), g, width = 10, height = 7, dpi = 150)
print(scores[, c("condition", "delta_MAE", "delta_RMSE")], row.names = FALSE)
print(colMeans(scores[c("delta_MAE", "delta_RMSE")]))
print(table(MAE_SS_lower = scores$delta_MAE < 0, RMSE_SS_lower = scores$delta_RMSE < 0))

