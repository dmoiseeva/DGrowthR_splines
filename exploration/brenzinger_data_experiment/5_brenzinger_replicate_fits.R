# Load shared paths relative to the RStudio project.
source(file.path(rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj")),
                 "exploration", "brenzinger_data_experiment", "paths.R"),
       local = TRUE)

# 1. Load the plates and the 20 curve IDs from the original experiment.
library(DGrowthR)
library(stringr)
library(mgcv)
library(ggplot2)

out <- replicate_dir
dir.create(out, showWarnings = FALSE)
previous <- read.csv(file.path(log_dir, "predictions.csv"))
selected <- unique(previous$curve_id)
hours <- c(0, 2, seq(2.739, by = 0.739, length.out = 18))
plates <- read_multiple_plates(file.path(src, "od_data"), time_vector = hours)

# 2. Match all three replicate plates by genotype and well.
db <- read.delim(file.path(src, "Database.txt"))
db$plate_name <- tools::file_path_sans_ext(db$file_id)
db$genotype <- sub("_[0-9]+$", "", db$Strain)
meta <- merge(plates$metadata, db[c("plate_name", "genotype", "Rep_Nr")],
              by = "plate_name")
meta$condition <- paste(meta$genotype, meta$well, sep = "_")
conditions <- meta$condition[match(selected, meta$curve_id)]
stopifnot(length(conditions) == 20, !anyNA(conditions), !anyDuplicated(conditions))
members <- subset(meta, condition %in% conditions)
members$original_id <- selected[match(members$condition, conditions)]
stopifnot(nrow(members) == 60, !anyDuplicated(members$curve_id),
          all(table(members$condition, factor(members$Rep_Nr, levels = 1:3)) == 1))
write.csv(members, file.path(out, "replicate_members.csv"), row.names = FALSE)

# 3. Transform each replicate using its own baseline before pooling observations.
wide <- plates$od_data[, c("Time", members$curve_id)]
stopifnot(all(is.finite(as.matrix(wide))), all(wide[members$curve_id] > 0))
object <- DGrowthRFromData(wide, metadata = members)
object <- preprocess_data(object, baseline = 1, log_transform = TRUE)
obs <- as.data.frame(object@od_data)
obs$condition <- members$condition[match(obs$curve_id, members$curve_id)]
stopifnot(all(table(obs$timepoint, obs$condition) == 3),
          all(obs$od[obs$timepoint == 0] == 0))

# 4. Fit one shared time trend per condition using all 60 observations.
set.seed(2024)
fits <- list()
for (id in conditions) {
  d <- obs[obs$condition == id, c("timepoint", "timepoint_n", "od")]
  gp <- fit_predict_gp(d, t_steps = 100, prepare_dataframe = TRUE)
  grid <- gp$prediction$prediction_dataframe
  cubic <- gam(od ~ s(timepoint, bs = "cr", k = 6, fx = TRUE), data = d)
  ps <- gam(od ~ s(timepoint, bs = "ps", k = 6, m = c(2, 2)), data = d, method = "REML")
  ss <- smooth.spline(d$timepoint, d$od, all.knots = TRUE, cv = FALSE)
  fits[[id]] <- data.frame(condition = id, hours = grid$timepoint, gp = grid$mean,
                           cubic = as.numeric(predict(cubic, newdata = grid)),
                           ps = as.numeric(predict(ps, newdata = grid)), ss = predict(ss, x = grid$timepoint)$y)
}
p <- do.call(rbind, fits)
stopifnot(nrow(p) == 2000, !anyDuplicated(p[c("condition", "hours")]),
          all(is.finite(as.matrix(p[c("gp", "cubic", "ps", "ss")]))))
write.csv(p, file.path(out, "predictions.csv"), row.names = FALSE)

# 5. Pair predictions by condition and time, then calculate agreement.
titles <- c(cubic = "Cubic regression spline", ps = "Penalized B-spline", ss = "Smoothing spline")
fit_limits <- range(p[c("gp", names(titles))])
diff_limits <- range(sweep(as.matrix(p[names(titles)]), 1, p$gp, "-"))
mean_obs <- aggregate(od ~ timepoint, obs, mean)
mean_diff_limits <- range(0, sapply(names(titles), function(method) {
  groups <- split(p[[method]] - p$gp, p$hours)
  range(sapply(groups, function(x) c(mean(x), quantile(x, c(0.25, 0.75)))))
}))
scores <- list()
for (method in names(titles)) {
  p$spline <- p[[method]]
  p$diff <- p$spline - p$gp
  scores[[method]] <- data.frame(method, MAE = mean(abs(p$diff)),
                                 RMSE = sqrt(mean(p$diff^2)), bias = mean(p$diff))

  # 6. Compare predictions directly with the identity line.
  scatter <- ggplot(p, aes(gp, spline)) +
    geom_point(colour = "#17637A", alpha = 0.25, size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    coord_equal(xlim = fit_limits, ylim = fit_limits) + theme_bw() +
    labs(title = titles[[method]], x = "GP (baseline-corrected log OD)",
         y = "Spline (baseline-corrected log OD)")
  ggsave(file.path(out, paste0(method, "_scatter.png")), scatter, width = 6, height = 6)

  # 7. Show signed differences over time for each triplicate.
  difference <- ggplot(p, aes(hours, diff)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
    geom_line(colour = "#17637A") + facet_wrap(~ condition, ncol = 4) +
    coord_cartesian(ylim = diff_limits) + theme_bw() +
    labs(title = paste(titles[[method]], "minus GP"), x = "Time (hours)",
         y = "Paired difference (baseline-corrected log OD)")
  ggsave(file.path(out, paste0(method, "_difference.png")), difference, width = 11, height = 9)

  # 8. Show mean predictions and the middle 50% of differences across conditions.
  m <- aggregate(cbind(gp, spline, diff) ~ hours, p, mean)
  q <- aggregate(diff ~ hours, p, quantile, probs = c(0.25, 0.75))
  png(file.path(out, paste0(method, "_means.png")), width = 1050, height = 900, res = 135)
  par(mfrow = c(2, 1), mar = c(3.6, 4.7, 2.2, 1))
  plot(m$hours, m$gp, type = "l", lwd = 2, col = "#175875",
       ylim = range(fit_limits, mean_obs$od), xlab = "Time (hours)",
       ylab = "Baseline-corrected log OD", main = paste(titles[[method]], "and GP: 20 triplicates"))
  lines(m$hours, m$spline, col = "#BB4C24", lty = 2, lwd = 2)
  points(mean_obs$timepoint, mean_obs$od, pch = 16, cex = 0.6)
  legend("topleft", c("GP", titles[[method]], "Mean observed"), lty = c(1, 2, NA),
         pch = c(NA, NA, 16), col = c("#175875", "#BB4C24", "black"), bty = "n")
  plot(m$hours, m$diff, type = "n", ylim = mean_diff_limits,
       xlab = "Time (hours)", ylab = "Spline minus GP (log OD)", main = "Paired differences across conditions")
  polygon(c(q$hours, rev(q$hours)), c(q$diff[,1], rev(q$diff[,2])), col = "#CBE2E8", border = NA)
  abline(h = 0, lty = 3)
  lines(m$hours, m$diff, lwd = 2, col = "#175875")
  rug(hours, ticksize = 0.03)
  legend("topright", c("Mean difference", "Middle 50% of conditions"),
         col = c("#175875", "#CBE2E8"), lwd = c(2, 8), bty = "n")
  dev.off()
}
scores <- do.call(rbind, scores)
write.csv(scores, file.path(out, "agreement.csv"), row.names = FALSE)
print(scores)

