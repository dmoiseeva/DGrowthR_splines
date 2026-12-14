# Load shared paths relative to the RStudio project.
source(file.path(rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj")),
                 "exploration", "brenzinger_data_experiment", "paths.R"),
       local = TRUE)

# 1. Load packages and set paths.
library(DGrowthR)
library(stringr)
library(mgcv)
library(ggplot2)

out <- log_dir
dir.create(out, showWarnings = FALSE)

# 2. Read the six plates on the common time scale from the DGrowthR tutorial.
hours <- c(0, 2, seq(from = 2.739, by = 0.739, length.out = 18))
plates <- read_multiple_plates(path_target = data_dir, time_vector = hours)
od <- plates$od_data

# 3. Randomly select 20 distinct curves from all 2,304 wells.
ids <- sort(setdiff(names(od), "Time"), method = "radix")
stopifnot(length(ids) == 2304, nrow(od) == 20)
set.seed(2024)
selected <- sample(ids, 20, replace = FALSE)
# 4. Log-transform OD, subtract each curve's first value, and clip below zero.
wide <- od[, c("Time", selected)]
stopifnot(all(is.finite(as.matrix(wide[selected]))), all(wide[selected] > 0))
object <- DGrowthRFromData(wide, metadata = data.frame(curve_id = selected))
object <- preprocess_data(object, baseline = 1, log_transform = TRUE,
                          skip_first_n_timepoints = 0)
observations <- as.data.frame(object@od_data)
fits <- list()

for (id in selected) {
  d <- observations[observations$curve_id == id, c("timepoint", "timepoint_n", "od")]
  d <- d[order(d$timepoint), ]
  expected <- pmax(0, log(od[[id]]) - log(od[[id]][1]))
  stopifnot(isTRUE(all.equal(d$od, expected)), all(d$timepoint == hours))

  # 5. Fit the GP and take its mean on a grid of 100 times.
  gp <- fit_predict_gp(d, t_steps = 100, prepare_dataframe = TRUE)
  grid <- gp$prediction$prediction_dataframe
  t <- grid$timepoint

  # 6. Fit each spline separately. Use six basis functions for both GAMs.
  cubic <- gam(od ~ s(timepoint, bs = "cr", k = 6, fx = TRUE), data = d)
  ps <- gam(od ~ s(timepoint, bs = "ps", k = 6, m = c(2, 2)),
            data = d, method = "REML")
  ss <- smooth.spline(d$timepoint, d$od, all.knots = TRUE, cv = FALSE)

  # 7. Pair each spline prediction with the GP mean at the same time.
  fits[[id]] <- data.frame(curve_id = id, hours = t, gp = grid$mean,
                           cubic = as.numeric(predict(cubic, newdata = grid)),
                           ps = as.numeric(predict(ps, newdata = grid)),
                           ss = predict(ss, x = t)$y)
}
p <- do.call(rbind, fits)
stopifnot(nrow(p) == 2000, !anyDuplicated(p[c("curve_id", "hours")]),
          all(is.finite(as.matrix(p[c("gp", "cubic", "ps", "ss")]))))
write.csv(p, file.path(out, "predictions.csv"), row.names = FALSE)

# 8. Plot all three comparisons on identical axes and measure agreement.
titles <- c(cubic = "Cubic regression spline", ps = "Penalized B-spline",
            ss = "Smoothing spline")
limits <- range(p[c("gp", names(titles))])
scores <- data.frame()
for (method in names(titles)) {
  difference <- p[[method]] - p$gp
  scores <- rbind(scores, data.frame(method, RMSE = sqrt(mean(difference^2)),
                                     MAE = mean(abs(difference))))
  png(file.path(out, paste0(method, "_vs_gp.png")), width = 780, height = 780,
      res = 120)
  par(pty = "s")
  plot(p$gp, p[[method]], xlim = limits, ylim = limits, asp = 1,
       xlab = "GP mean (baseline-corrected log OD)", ylab = "Spline prediction (baseline-corrected log OD)",
       main = titles[[method]], pch = 16, cex = 0.55, col = "#24678240")
  abline(0, 1, lty = 2, col = "#A53E24")
  dev.off()
}
write.csv(scores, file.path(out, "agreement.csv"), row.names = FALSE)
print(scores)

# 9. Plot signed differences over time for each curve on a common scale.
p$difference <- p$ss - p$gp
comparison <- ggplot(p, aes(hours, difference)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_line(colour = "#17637A", linewidth = 0.65) +
  geom_rug(data = observations, aes(x = timepoint), inherit.aes = FALSE,
           sides = "b", colour = "grey65", linewidth = 0.25) +
  facet_wrap(~ curve_id, ncol = 4) +
  labs(title = "Where do the smoothing spline and GP differ?",
       x = "Time (hours)", y = "Smoothing spline minus GP (baseline-corrected log OD)",
       caption = "Ticks along the bottom of each panel mark measurement times.") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(out, "ss_minus_gp_by_time.png"), comparison,
       width = 11, height = 9, dpi = 150)

