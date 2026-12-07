# Comparison of fit quality — Training Error

methods <- c("CR", "PS", "TP", "SS")

models <- setNames(
  lapply(
    methods,
    function(m) {
      fit_spline(curve_data, m, k = 6)
    }
  ),
  methods
)

training_results <- bind_rows(
  lapply(methods, function(m) {

    model <- models[[m]]

    predicted <- predict_spline(
      model,
      curve_data$timepoint
    )

    data.frame(
      method = m,
      RMSE_train = rmse(
        curve_data$od, predicted
      ),
      MAE_train = mae(
        curve_data$od, predicted
      ),
      EDF = get_edf(model),
      AIC = if (inherits(model, "gam")) {
        AIC(model)
      } else {
        NA_real_
      }
    )
  })
)

print(training_results)

# Leave-One-Out Cross-Validation

cross_validate_spline <- function(
    data,
    method,
    k = 6
) {

  data <- data[order(data$timepoint), ]

  times <- sort(unique(data$timepoint))

  if (length(times) < 6) {
    stop("Not enough timepoints for CV.")
  }

  # Exclude boundary points from testing
  test_times <- times[
    -c(1, length(times))
  ]

  errors <- lapply(test_times, function(t) {

    train <- data[data$timepoint != t, ]
    test  <- data[data$timepoint == t, ]

    # Refit the model for every fold
    model <- fit_spline(
      train,
      method,
      k = k
    )

    predicted <- predict_spline(
      model,
      test$timepoint
    )

    data.frame(
      timepoint = test$timepoint,
      observed = test$od,
      predicted = predicted,
      error = test$od - predicted
    )

  })

  errors <- bind_rows(errors)

  data.frame(
    method = method,

    RMSE_CV = rmse(
      errors$observed,
      errors$predicted
    ),

    MAE_CV = mae(
      errors$observed,
      errors$predicted
    ),

    n_test = nrow(errors)
  )
}

# Cross-validation for all 4 methods
cv_results <- bind_rows(
  lapply(methods, function(m) {

    cross_validate_spline(
      curve_data,
      method = m,
      k = 6
    )

  })
)

comparison <- training_results |>
  left_join(cv_results, by = "method") |>
  arrange(RMSE_CV)

print(comparison)

# The universal function of derivatives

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

# Calculating the derivatives for all four models

time_range <- range(curve_data$timepoint)

h <- 0.001 * diff(time_range)

# Avoid extrapolation during differentiation
derivative_grid <- seq(
  time_range[1] + h,
  time_range[2] - h,
  length.out = 500
)

derivative_results <- bind_rows(
  lapply(methods, function(m) {

    calculate_derivatives(
      model = models[[m]],
      timepoints = derivative_grid,
      h = h
    ) |>
      mutate(method = m)

  })
)

# Sensitivity Analysis for k

parameter_grid <- expand.grid(
  method = c("CR", "PS", "TP"),
  k = c(4, 5, 6, 7, 8),
  stringsAsFactors = FALSE
)

sensitivity_results <- map_dfr(
  seq_len(nrow(parameter_grid)),

  function(i) {

    m <- parameter_grid$method[i]
    k_value <- parameter_grid$k[i]

    cross_validate_spline(
      curve_data,
      method = m,
      k = k_value
    ) |>
      mutate(k = k_value)

  }
)

print(sensitivity_results)

# Plot the relationship between RMSE and k
ggplot(
  sensitivity_results,
  aes(
    x = k,
    y = RMSE_CV,
    color = method
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_x_continuous(
    breaks = c(4, 5, 6, 7, 8)
  ) +
  labs(
    title = "Sensitivity to basis dimension",
    x = "Basis dimension k",
    y = "Cross-validation RMSE"
  ) +
  theme_minimal()

# Comparison of computation times

benchmark_results <- microbenchmark(

  CR = fit_spline(
    curve_data, "CR", k = 6
  ),

  PS = fit_spline(
    curve_data, "PS", k = 6
  ),

  TP = fit_spline(
    curve_data, "TP", k = 6
  ),

  SS = fit_spline(
    curve_data, "SS"
  ),

  times = 100
)

print(
  summary(benchmark_results)
)

boxplot(
  benchmark_results,
  log = TRUE
)
