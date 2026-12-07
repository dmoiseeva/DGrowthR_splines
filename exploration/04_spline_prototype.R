# Cubic Regression Spline (CR) with K = 6

model_cr <- gam(
  od ~ s(timepoint, bs = "cr", k = 8),
  data = curve_data,
  family = gaussian(),
  method = "REML"
)

summary(model_cr)

# P-spline (PS)

# parameter m = c(2, 2) defines a cubic B-spline basis and
# a penalty on the second differences of the coefficients
# This allows us to compare two different methods of controlling smoothness.

model_ps <- gam(
  od ~ s(
    timepoint,
    bs = "ps",
    k = 6,
    m = c(2, 2)
  ),
  data = curve_data,
  family = gaussian(),
  method = "REML"
)

summary(model_ps)

# Thin Plate Regression Spline (TP)

model_tp <- gam(
  od ~ s(timepoint, bs = "tp", k = 6),
  data = curve_data,
  family = gaussian(),
  method = "REML"
)

summary(model_tp)

# Cubic Smoothing Spline
model_ss <- smooth.spline(
  x = curve_data$timepoint,
  y = curve_data$od,
  all.knots = TRUE,
  cv = FALSE
)

print(model_ss)

# Comparing predictions on a single graph

prediction_grid <- data.frame(
  timepoint = seq(
    min(curve_data$timepoint),
    max(curve_data$timepoint),
    length.out = 500
  )
)

predictions <- data.frame(
  timepoint = prediction_grid$timepoint,

  CR = as.numeric(
    predict(model_cr, newdata = prediction_grid)
  ),

  PS = as.numeric(
    predict(model_ps, newdata = prediction_grid)
  ),

  TP = as.numeric(
    predict(model_tp, newdata = prediction_grid)
  ),

  SS = predict(
    model_ss,
    x = prediction_grid$timepoint
  )$y
)

head(predictions)


predictions_long <- predictions |>
  pivot_longer(
    cols = -timepoint,
    names_to = "method",
    values_to = "prediction"
  )

# Converting the results to a long format

predictions_long <- predictions |>
  pivot_longer(
    cols = -timepoint,
    names_to = "method",
    values_to = "prediction"
  )

# Creating a comparative chart

ggplot() +
  geom_point(
    data = curve_data,
    aes(x = timepoint, y = od),
    size = 2.8,
    color = "black"
  ) +
  geom_line(
    data = predictions_long,
    aes(
      x = timepoint,
      y = prediction,
      color = method,
      linetype = method
    ),
    linewidth = 1.1
  ) +
  scale_color_manual(
    values = c(
      CR = "#2563EB",
      PS = "#16A34A",
      TP = "#9333EA",
      SS = "#D97706"
    )
  ) +
  labs(
    title = "Comparison of spline models",
    subtitle = selected_curve,
    x = "Time",
    y = "Baseline-corrected log(OD)",
    color = "Method",
    linetype = "Method"
  ) +
  theme_minimal(base_size = 13)

# Creating a universal function for models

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

fit_spline(curve_data, "CR")
fit_spline(curve_data, "PS")
fit_spline(curve_data, "TP")
fit_spline(curve_data, "SS")

# Universal prediction function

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

model <- fit_spline(curve_data, "PS")

predict_spline(
  model,
  timepoints = c(2.5, 3.5, 4.5)
)

# Selecting metrics for comparison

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
