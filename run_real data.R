#!/usr/bin/env Rscript
# Edit the settings here and source the entire file in RStudio.
# From a terminal: Rscript "run_real data.R"
# Each run saves one workbook in a folder named for its Shanghai start time.

real_data_settings <- list(
  policy = "random_extension",
  min_hours = 800,                         # natural hours must be strictly above 800
  target_hours = seq(1600, 2000, by = 50), # natural hours must be strictly below delta
  increments_hours = 40 * c(8, 12, 16),    # 1 extra week = 40 classroom hours; equal chances
  move_probability = c(0.50, 0.75, 0.90),  # p = chance of an extension for an eligible trainee
  specifications = "discussion_all",
  folds = 5L, inner_folds = 3L, seed = 304001L,
  degree = 2L, bandwidth = 1.5,  # simulation's PDML feature map
  n_rbf = "auto",         # ceiling(n_training^0.35) Gaussian landmarks
  lambda_multipliers = c(0.001, 0.1, 10), gamma = 0.01
)

if (.Platform$OS.type == "windows" &&
    any(Sys.getenv(c("LC_ALL", "LC_CTYPE", "LANG")) == "C.UTF-8") &&
    !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE))
}

real_data_root <- function() {
  frames <- vapply(sys.frames(), function(f) {
    if (is.character(f$ofile) && length(f$ofile) == 1L) f$ofile else ""
  }, character(1))
  cli <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(sub("^--file=", "", cli), frames)
  paths <- gsub("~+~", " ", paths, fixed = TRUE)
  paths <- paths[basename(paths) == "run_real data.R" & file.exists(paths)]
  if (length(paths)) return(dirname(normalizePath(tail(paths, 1L), winslash = "/")))
  if (file.exists("run_real data.R")) return(normalizePath(".", winslash = "/"))
  stop("Source run_real data.R by its full path so the project can be located.")
}

local({
  root <- real_data_root()
  app <- file.path(root, "real data application")
  # Reuse the simulation's feature maps, fitting routines and run-folder naming.
  source(file.path(root, "R", "features.R"), local = TRUE)
  source(file.path(root, "R", "minimax.R"), local = TRUE)
  source(file.path(root, "R", "estimation.R"), local = TRUE)
  source(file.path(root, "R", "simulation.R"), local = TRUE)
  source(file.path(app, "target_hours.R"), local = TRUE)
  source(file.path(app, "report_workbook.R"), local = TRUE)
  source(file.path(app, "application.R"), local = TRUE)
  run_jobcorps_application(app, real_data_settings)
})
