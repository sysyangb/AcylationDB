#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
scripts_dir <- dirname(script_path)

panel_scripts <- c(
  "plot_Figure1A_data_landscape.R",
  "plot_Figure1B_dataset_paired_box.R",
  "plot_Figure1CD_site_distribution_kegg.R",
  "plot_Figure1E_top20_regulators.R",
  "plot_Figure1F_database_site_heatmap.R"
)

rscript <- file.path(R.home("bin"), "Rscript")
for (panel_script in panel_scripts) {
  script_file <- file.path(scripts_dir, panel_script)
  if (!file.exists(script_file)) stop("Missing panel script: ", script_file)
  message("Running ", panel_script)
  command <- paste(shQuote(rscript), shQuote(script_file))
  status <- system(command)
  if (!identical(status, 0L)) stop("Panel script failed: ", panel_script)
}

message("All Figure 1 A-F panels were exported as PDF and PNG.")
