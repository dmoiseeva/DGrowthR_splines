# Load shared paths relative to the RStudio project.
source(file.path(rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj")),
                 "exploration", "brenzinger_data_experiment", "paths.R"),
       local = TRUE)

# 1. Load the same 20 conditions and their three replicate IDs.
library(DGrowthR)
library(stringr)
library(mgcv)

out <- replicate_dir
members <- read.csv(file.path(out, "replicate_members.csv"))
conditions <- unique(members$condition)
stopifnot(length(conditions) == 20, nrow(members) == 60,
          !anyDuplicated(members$curve_id),
          all(table(members$condition, factor(members$Rep_Nr, levels = 1:3)) == 1))

# 2. Transform each replicate separately using its own initial OD.
hours <- c(0, 2, seq(2.739, by = 0.739, length.out = 18))
plates <- read_multiple_plates(data_dir,
                               time_vector = hours)
wide <- plates$od_data[, c("Time", members$curve_id)]
stopifnot(all(is.finite(as.matrix(wide))), all(wide[members$curve_id] > 0))
object <- DGrowthRFromData(wide, metadata = members)
object <- preprocess_data(object, baseline = 1, log_transform = TRUE)
obs <- as.data.frame(object@od_data)
stopifnot(all(table(obs$timepoint, obs$curve_id) == 1), all(obs$od[obs$timepoint == 0] == 0))

# 3. Hold out one entire replicate and pool the other two for training.
set.seed(2024)
folds <- list()
for (condition in conditions) {
  ids <- members$curve_id[members$condition == condition]
  for (held_id in ids) {
    train <- obs[obs$curve_id %in% setdiff(ids, held_id), c("timepoint", "timepoint_n", "od")]
    test <- obs[obs$curve_id == held_id, ]
    test <- test[order(test$timepoint), ]
    stopifnot(nrow(train) == 40, identical(as.numeric(test$timepoint), hours))

    # 4. Refit all four models and predict exactly at the 20 measurement times.
    interior <- hours[-c(1, length(hours))]
    gp <- fit_predict_gp(train, t_steps = 2, pred_for_t = interior, prepare_dataframe = TRUE)
    grid <- gp$prediction$prediction_dataframe
    stopifnot(identical(as.numeric(grid$timepoint), hours))
    cubic <- gam(od ~ s(timepoint, bs = "cr", k = 6, fx = TRUE), data = train)
    ps <- gam(od ~ s(timepoint, bs = "ps", k = 6, m = c(2, 2)), data = train, method = "REML")
    ss <- smooth.spline(train$timepoint, train$od, all.knots = TRUE, cv = FALSE)
    predictions <- list(GP = grid$mean,
                        cubic = as.numeric(predict(cubic, newdata = test["timepoint"])),
                        ps = as.numeric(predict(ps, newdata = test["timepoint"])),
                        ss = predict(ss, x = hours)$y)
    for (method in names(predictions)) {
      folds[[length(folds) + 1L]] <- data.frame(
        condition, held_id, method, hours, observed = test$od, predicted = predictions[[method]])
    }
  }
}

# 5. Score predictions against the held-out replicate on the transformed scale.
results <- do.call(rbind, folds)
results$error <- results$predicted - results$observed
stopifnot(nrow(results) == 4800, all(is.finite(results$error)),
          !anyDuplicated(results[c("held_id", "method", "hours")]))
write.csv(results, file.path(out, "replicate_holdout_predictions.csv"), row.names = FALSE)

# 6. Pool errors across folds and check the ranking without the baseline.
scores <- list()
for (scope in c("all_times", "after_baseline")) {
  for (method in names(predictions)) {
    rows <- results$method == method & (scope == "all_times" | results$hours > 0)
    e <- results$error[rows]
    scores[[length(scores) + 1L]] <- data.frame(
      scope, method, n = length(e), MAE = mean(abs(e)), RMSE = sqrt(mean(e^2)))
  }
}
scores <- do.call(rbind, scores)
print(scores, row.names = FALSE)
write.csv(scores, file.path(out, "replicate_holdout_scores.csv"), row.names = FALSE)

