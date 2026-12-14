# Locate the scripts from any directory inside the RStudio project.
local({
  root <- rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj"))
  folder <- file.path(root, "exploration", "brenzinger_data_experiment")
  scripts <- c(
    "1_brenzinger_log_spline_gp.R",
    "2_brenzinger_mean_curves.R",
    "3_brenzinger_holdout.R",
    "4_brenzinger_pair_holdout.R",
    "5_brenzinger_replicate_fits.R",
    "6_brenzinger_replicate_holdout.R",
    "7_brenzinger_condition_differences.R",
    "8_brenzinger_condition_bootstrap.R"
  )

  # Run in dependency order with separate variables for each step.
  for (script in scripts) {
    message("Running ", script)
    source(file.path(folder, script), local = new.env(parent = globalenv()))
  }
})

