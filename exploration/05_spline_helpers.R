# Shared model, validation, and growth-summary functions for the spline notebooks.

fit_spline <- function(data, method, k = 6) {

  n_unique <- length(unique(data$timepoint))

  if (n_unique < 5) {
    stop("Not enough unique timepoints.")
  }

  if (method == "SS") {

    return(
      smooth.spline(
        x = data$timepoint,
        y = data$od,
        all.knots = TRUE,
        cv = FALSE
      )
    )

  }

  if (!method %in% c("CR", "PS", "TP")) {
    stop("Unknown spline method.")
  }

  k <- min(k, n_unique - 1L)

  if (method == "CR") {

    formula <- od ~ s(
      timepoint, bs = "cr", k = k
    )

  } else if (method == "PS") {

    formula <- od ~ s(
      timepoint, bs = "ps", k = k,
      m = c(2, 2)
    )

  } else if (method == "TP") {

    formula <- od ~ s(
      timepoint, bs = "tp", k = k
    )

  }

  model <- gam(
    formula,
    data = data,
    family = gaussian(),
    method = "REML"
  )

  return(model)
}

predict_spline <- function(model, timepoints) {

  if (inherits(model, "smooth.spline")) {

    return(
      predict(model, x = timepoints)$y
    )

  }

  if (inherits(model, "gam")) {

    return(
      as.numeric(
        predict(
          model,
          newdata = data.frame(
            timepoint = timepoints
          ),
          type = "response"
        )
      )
    )

  }

  stop("Unsupported model class.")
}

rmse <- function(observed, predicted) {

  sqrt(mean((observed - predicted)^2))

}

mae <- function(observed, predicted) {

  mean(abs(observed - predicted))

}

get_edf <- function(model) {

  if (inherits(model, "smooth.spline")) {
    return(model$df)
  }

  if (inherits(model, "gam")) {
    return(sum(model$edf))
  }

  return(NA_real_)
}

get_cv_predictions <- function(data, method, k = 6) {

  # Identify internal timepoints for validation
  times <- sort(unique(data$timepoint))

  stopifnot(length(times) >= 6L)

  test_times <- times[-c(1, length(times))]

  # Refit the model for each held-out timepoint
  bind_rows(
    lapply(test_times, function(t) {

      train <- data[data$timepoint != t, ]
      test <- data[data$timepoint == t, ]

      fitted_model <- fit_spline(
        train,
        method = method,
        k = k
      )

      predictions <- predict_spline(
        fitted_model,
        test$timepoint
      )

      # Store prediction errors
      data.frame(
        method = method,
        timepoint = test$timepoint,
        observed = test$od,
        predicted = predictions,
        error = test$od - predictions
      )
    })
  )
}

calculate_derivatives <- function(
    model,
    timepoints,
    h
) {

  f0 <- predict_spline(
    model, timepoints
  )

  fp <- predict_spline(
    model, timepoints + h
  )

  fm <- predict_spline(
    model, timepoints - h
  )

  first_derivative <- (
    fp - fm
  ) / (2 * h)

  second_derivative <- (
    fp - 2 * f0 + fm
  ) / h^2

  data.frame(
    timepoint = timepoints,
    prediction = f0,
    d1 = first_derivative,
    d2 = second_derivative
  )
}

calculate_growth_parameters <- function(
    model,
    t_min,
    t_max,
    n_grid = 500
) {

  # Full grid for growth and AUC
  grid <- seq(
    t_min, t_max,
    length.out = n_grid
  )

  f <- predict_spline(model, grid)

  # Trapezoidal integration
  auc <- sum(
    diff(grid) *
      (head(f, -1) + tail(f, -1)) / 2
  )

  i_max <- which.max(f)

  # Growth loss after maximum growth
  growth_loss <- max(f) -
    min(f[i_max:length(f)])

  # Derivative grid
  h <- 0.001 * (t_max - t_min)

  t_der <- seq(
    t_min + h,
    t_max - h,
    length.out = n_grid
  )

  d <- calculate_derivatives(
    model,
    timepoints = t_der,
    h = h
  )

  i_rate <- which.max(d$d1)

  max_rate <- d$d1[i_rate]
  max_rate_time <- d$timepoint[i_rate]

  # Doubling time
  doubling_time <- if (max_rate > 0) {
    log(2) / max_rate
  } else {
    NA_real_
  }

  # Candidate lag phase end
  before <- which(
    d$timepoint < max_rate_time
  )

  lag_time <- NA_real_

  if (length(before) > 0 && max_rate > 0) {

    j <- before[which.max(d$d2[before])]

    if (d$d2[j] > 0) {
      lag_time <- d$timepoint[j]
    }

  }

  # Candidate stationary phase start
  after <- which(
    d$timepoint > max_rate_time
  )

  stationary_time <- NA_real_

  if (length(after) > 0 && max_rate > 0) {

    j <- after[which.min(d$d2[after])]

    if (d$d2[j] < 0) {
      stationary_time <- d$timepoint[j]
    }

  }

  data.frame(
    AUC = auc,
    max_growth = max(f),
    max_growth_time = grid[i_max],
    growth_loss = growth_loss,
    max_growth_rate = max_rate,
    max_growth_rate_time = max_rate_time,
    min_growth_rate = min(d$d1),
    doubling_time = doubling_time,
    lag_phase_time = lag_time,
    stationary_phase_time = stationary_time
  )
}
