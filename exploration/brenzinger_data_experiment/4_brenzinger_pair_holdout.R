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

  # 3. Remove two neighbors with equally spaced retained points on both sides.
  for (i in 3:(nrow(d) - 2)) {
    pair <- c(i, i + 1)
    window <- d$timepoint[(i - 1):(i + 2)]
    stopifnot(all(abs(diff(window) - 0.739) < 1e-10))
    train <- d[-pair, ]
    test <- d[pair, ]
    t <- test$timepoint

    # 4. Refit each model once and predict both missing measurements.
    gp <- fit_predict_gp(train, t_steps = 2, pred_for_t = t, prepare_dataframe = TRUE)
    grid <- gp$prediction$prediction_dataframe
    rows <- match(t, grid$timepoint)
    stopifnot(!anyNA(rows))
    cubic <- gam(od ~ s(timepoint, bs = "cr", k = 6, fx = TRUE), data = train)
    ps <- gam(od ~ s(timepoint, bs = "ps", k = 6, m = c(2, 2)),
              data = train, method = "REML")
    ss <- smooth.spline(train$timepoint, train$od, all.knots = TRUE, cv = FALSE)

    predictions <- list(GP = grid$mean[rows],
                        cubic = as.numeric(predict(cubic, newdata = test["timepoint"])),
                        ps = as.numeric(predict(ps, newdata = test["timepoint"])),
                        ss = predict(ss, x = t)$y)
    for (method in names(predictions)) {
      folds[[length(folds) + 1L]] <- data.frame(
        curve_id = id, left = window[1], right = window[4], position = 1:2,
        hours = t, method, observed = test$od, predicted = predictions[[method]])
    }
  }
}

# 5. Match each target to its previous single-point holdout for a fair comparison.
pairs <- do.call(rbind, folds)
pairs$error <- pairs$predicted - pairs$observed
single <- read.csv(file.path(out, "holdout_predictions.csv"))
matched <- merge(pairs, single[c("curve_id", "hours", "method", "observed", "error")],
                 by = c("curve_id", "hours", "method"), suffixes = c("", "_single"))
stopifnot(nrow(pairs) == 2560, nrow(matched) == nrow(pairs),
          all(is.finite(pairs$error)), all(abs(matched$observed - matched$observed_single) < 1e-10),
          !anyDuplicated(pairs[c("curve_id", "left", "position", "method")]))
write.csv(pairs, file.path(out, "pair_holdout_predictions.csv"), row.names = FALSE)

# 6. Compare both gap sizes on the same targets, then compare with two hours.
groups <- list(single_matched = transform(matched, error = error_single),
               pair = pairs, first_in_pair = subset(pairs, position == 1),
               second_in_pair = subset(pairs, position == 2),
               earliest_pair = subset(pairs, left == 2),
               at_2h = subset(single, hours == 2))
scores <- list()
for (group in names(groups)) {
  for (method in names(predictions)) {
    e <- groups[[group]]$error[groups[[group]]$method == method]
    scores[[length(scores) + 1L]] <- data.frame(
      group, method, n = length(e), MAE = mean(abs(e)),
      RMSE = sqrt(mean(e^2)), bias = mean(e))
  }
}
scores <- do.call(rbind, scores)
print(scores, row.names = FALSE)
write.csv(scores, file.path(out, "pair_holdout_scores.csv"), row.names = FALSE)

