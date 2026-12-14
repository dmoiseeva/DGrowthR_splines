# Load shared paths relative to the RStudio project.
source(file.path(rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj")),
                 "exploration", "brenzinger_data_experiment", "paths.R"),
       local = TRUE)

# 1. Load the original plates and reuse the exact 20 curve IDs.
library(DGrowthR)
library(stringr)
library(mgcv)

out <- log_dir
previous <- read.csv(file.path(out, "predictions.csv"))
ids <- unique(previous$curve_id)
hours <- c(0, 2, seq(from = 2.739, by = 0.739, length.out = 18))
plates <- read_multiple_plates(data_dir,
                               time_vector = hours)
wide <- plates$od_data[, c("Time", ids)]
stopifnot(length(ids) == 20, all(is.finite(as.matrix(wide))), all(wide[ids] > 0))

# 2. Transform the response. The baseline at time zero is always retained.
object <- DGrowthRFromData(wide, metadata = data.frame(curve_id = ids))
object <- preprocess_data(object, baseline = 1, log_transform = TRUE,
                          skip_first_n_timepoints = 0)
obs <- as.data.frame(object@od_data)
set.seed(2024)
folds <- list()

for (id in ids) {
  d <- obs[obs$curve_id == id, c("timepoint", "timepoint_n", "od")]
  d <- d[order(d$timepoint), ]
  stopifnot(identical(as.numeric(d$timepoint), hours))

  # 3. Hold out each interior measurement once, keeping both endpoints.
  for (i in 2:(nrow(d) - 1)) {
    train <- d[-i, ]
    test <- d[i, ]
    t <- test$timepoint

    # 4. Refit all four models and evaluate them exactly at the held-out time.
    gp <- fit_predict_gp(train, t_steps = 2, pred_for_t = t, prepare_dataframe = TRUE)
    grid <- gp$prediction$prediction_dataframe
    stopifnot(sum(grid$timepoint == t) == 1)
    cubic <- gam(od ~ s(timepoint, bs = "cr", k = 6, fx = TRUE), data = train)
    ps <- gam(od ~ s(timepoint, bs = "ps", k = 6, m = c(2, 2)),
              data = train, method = "REML")
    ss <- smooth.spline(train$timepoint, train$od, all.knots = TRUE, cv = FALSE)

    predictions <- c(GP = grid$mean[grid$timepoint == t],
                     cubic = as.numeric(predict(cubic, newdata = test["timepoint"])),
                     ps = as.numeric(predict(ps, newdata = test["timepoint"])),
                     ss = predict(ss, x = t)$y)
    folds[[length(folds) + 1L]] <- data.frame(
      curve_id = id, hours = t, method = names(predictions),
      observed = test$od, predicted = unname(predictions))
  }
}

# 5. Save all held-out predictions and signed errors.
results <- do.call(rbind, folds)
results$error <- results$predicted - results$observed
stopifnot(nrow(results) == 1440, all(is.finite(results$error)),
          !anyDuplicated(results[c("curve_id", "hours", "method")]))
write.csv(results, file.path(out, "holdout_predictions.csv"), row.names = FALSE)

# 6. Compare all interior times, two hours, and the remaining interior times.
groups <- list(all = results, at_2h = subset(results, hours == 2),
               after_2h = subset(results, hours > 2))
scores <- list()
for (group in names(groups)) {
  for (method in c("GP", "cubic", "ps", "ss")) {
    e <- groups[[group]]$error[groups[[group]]$method == method]
    scores[[length(scores) + 1L]] <- data.frame(
      group, method, n = length(e), RMSE = sqrt(mean(e^2)),
      MAE = mean(abs(e)), bias = mean(e), over = sum(e > 0))
  }
}
scores <- do.call(rbind, scores)
print(scores, row.names = FALSE)
write.csv(scores, file.path(out, "holdout_scores.csv"), row.names = FALSE)

