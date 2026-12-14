# Locate the repository from the project root or any subdirectory.
root <- rprojroot::find_root(rprojroot::has_file("DGrowthR.Rproj"))
experiment <- file.path(root, "exploration", "brenzinger_data_experiment")
src <- file.path(root, "Source_Data", "Brenzinger_2024")
data_dir <- file.path(src, "od_data")

# Check the input files before fitting models.
if (length(list.files(data_dir, pattern = "_OD[.]txt$")) != 6L ||
    !file.exists(file.path(src, "Database.txt"))) {
  stop("Check the six OD files and Database.txt in ", src)
}

# Preserve the original output layout inside the experiment directory.
log_dir <- file.path(experiment, "brenzinger_log_gp_results")
replicate_dir <- file.path(experiment, "brenzinger_replicate_results")

