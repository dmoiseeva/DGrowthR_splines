
library(DGrowthR)
library(mgcv)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(microbenchmark)

set.seed(42)

# Load built-in datasets
od_raw <- DGrowthR::example_od_data
metadata <- DGrowthR::example_metadata

# Inspect the dimensions
dim(od_raw)
dim(metadata)

# Inspect the structure
str(od_raw)
str(metadata)

# Show first observations
head(od_raw[, 1:5])
head(metadata)

# Available treatments
unique(metadata$Treatment)

# Number of curves per treatment
table(metadata$Treatment)

# DGrowthR object
dg <- DGrowthRFromData(
  od_data = od_raw,
  metadata = metadata
)

show(dg)

# Inspect available slots
slotNames(dg)

# Visualisation of the original curves
plot_growth_curves(
  dg,
  color = "Treatment"
)

# Check for missing, zero and negative values

raw_values <- as.matrix(
  od_raw[, setdiff(names(od_raw), "Time")]
)

sum(!is.finite(raw_values))
sum(raw_values <= 0, na.rm = TRUE)

range(raw_values, na.rm = TRUE)

# Pre-treatment
dg <- preprocess_data(
  object = dg,
  baseline = 1,
  log_transform = TRUE,
  skip_first_n_timepoints = 0
)

# Visualize preprocessed data
plot_growth_curves(
  dg,
  color = "Treatment"
)

# Inspect preprocessed observations
head(dg@od_data)

growth_data <- dg@od_data |>
  as.data.frame() |>
  select(curve_id, timepoint, od) |>
  filter(
    is.finite(timepoint),
    is.finite(od)
  ) |>
  arrange(curve_id, timepoint)

head(growth_data)

# Number of observations
nrow(growth_data)

# Number of individual curves
n_distinct(growth_data$curve_id)

# Number of unique timepoints per curve
growth_data |>
  group_by(curve_id) |>
  summarise(
    n_time = n_distinct(timepoint),
    .groups = "drop"
  ) |>
  count(n_time)

# Choosing a single growth curve
selected_curve <- "DMSO_0.05_1"

curve_data <- growth_data |>
  filter(curve_id == selected_curve) |>
  arrange(timepoint)

print(curve_data)

stopifnot(
  n_distinct(curve_data$timepoint) >= 6
)

# Visualizing it

ggplot(
  curve_data,
  aes(x = timepoint, y = od)
) +
  geom_point(size = 3) +
  geom_line(
    linetype = "dashed",
    color = "grey50"
  ) +
  labs(
    title = selected_curve,
    x = "Time",
    y = "Baseline-corrected log(OD)"
  ) +
  theme_minimal()
