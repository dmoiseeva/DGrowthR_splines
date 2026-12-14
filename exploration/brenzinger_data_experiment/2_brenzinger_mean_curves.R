# Load shared paths relative to the RStudio project.
source(file.path(rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj")),
                 "exploration", "brenzinger_data_experiment", "paths.R"),
       local = TRUE)

# 1. Load the predictions and check that each time has the same 20 curves.
out <- log_dir
p <- read.csv(file.path(out, "predictions.csv"))
ids <- unique(p$curve_id)
stopifnot(length(ids) == 20, !anyDuplicated(p[c("hours", "curve_id")]),
          all(table(p$hours) == 20))
methods <- c(cubic = "Cubic regression spline", ps = "Penalized B-spline",
             ss = "Smoothing spline")

# 2. Recover the mean observed response at the actual measurement times.
library(DGrowthR)
library(stringr)
hours <- c(0, 2, seq(from = 2.739, by = 0.739, length.out = 18))
plates <- read_multiple_plates(data_dir,
                               time_vector = hours)
object <- DGrowthRFromData(plates$od_data[, c("Time", ids)],
                           metadata = data.frame(curve_id = ids))
object <- preprocess_data(object, baseline = 1, log_transform = TRUE)
observed <- aggregate(od ~ timepoint, object@od_data, mean)

# 3. Compute paired differences within curves before averaging over curves.
means <- aggregate(p[c("gp", names(methods))], list(hours = p$hours), mean)
summaries <- list()
for (method in names(methods)) {
  by_time <- split(p[[method]] - p$gp, factor(p$hours, levels = means$hours))
  summaries[[method]] <- data.frame(
    hours = means$hours, difference = sapply(by_time, mean),
    lower = sapply(by_time, quantile, probs = 0.25),
    upper = sapply(by_time, quantile, probs = 0.75))
}

# 4. Use shared scales so differences can be compared across figures.
fit_limits <- range(means[c("gp", names(methods))], observed$od)
all_differences <- do.call(rbind, summaries)
difference_limits <- range(0, all_differences[c("difference", "lower", "upper")])

# 5. Draw the mean fits and the middle 50% of paired differences.
for (method in names(methods)) {
  s <- summaries[[method]]
  png(file.path(out, paste0("mean_", method, "_gp.png")),
      width = 1050, height = 900, res = 135)
  par(mfrow = c(2, 1), mar = c(3.6, 4.7, 2.1, 1))
  plot(means$hours, means$gp, type = "l", lwd = 3, col = "#175875",
       ylim = fit_limits, xlab = "Time (hours)", ylab = "Baseline-corrected log OD",
       main = paste(methods[[method]], "and GP: means across 20 curves"))
  lines(means$hours, means[[method]], lty = 2, lwd = 2, col = "#BB4C24")
  points(observed$timepoint, observed$od, pch = 16, cex = 0.65)
  legend("topleft", c("GP", methods[[method]], "Mean observed"),
         col = c("#175875", "#BB4C24", "black"), lty = c(1, 2, NA),
         pch = c(NA, NA, 16), bty = "n")
  plot(s$hours, s$difference, type = "n", ylim = difference_limits,
       xlab = "Time (hours)", ylab = "Spline minus GP (log OD)",
       main = "Paired differences across the same curves")
  polygon(c(s$hours, rev(s$hours)), c(s$lower, rev(s$upper)),
          col = "#CBE2E8", border = NA)
  abline(h = 0, lty = 3)
  lines(s$hours, s$difference, col = "#175875", lwd = 2)
  rug(observed$timepoint, col = "grey50", ticksize = 0.025)
  legend("topright", c("Mean difference", "Middle 50% of curves"),
         col = c("#175875", "#CBE2E8"), lwd = c(2, 8), bty = "n")
  dev.off()
  peak <- which.max(abs(s$difference))
  cat(method, "peak at", s$hours[peak], "hours:", s$difference[peak], "\n")
}
print(head(observed, 3))
print(means[1, ])

