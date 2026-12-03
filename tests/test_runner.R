run_runner_tests <- function(project_dir) {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  old_options <- options(proximal_simulation.configure_only = TRUE)
  on.exit(options(old_options), add = TRUE)
  env <- new.env(parent = globalenv())
  source(file.path(project_dir, "run_simulation.R"), local = env)
  settings <- env$simulation_settings
  stopifnot(identical(settings$sample_sizes, c(500L, 1000L, 2000L)),
            settings$replications == 1000L, settings$workers == 6L,
            identical(settings$scenarios, c("dh_aligned", "nonlinear")),
            identical(settings$methods, c("PDML_minimax_RKHS", "DH2020_X",
              "Oracle_known_bridges", "Oracle_DH2020_U")), settings$output_dir == "results",
            is.null(settings$resume_dir), settings$export_excel,
            identical(settings$keep_checkpoints, FALSE))
  # Direct edits are authoritative; there are no intermediate-run presets.
  settings$sample_sizes <- c(700L, 1300L)
  settings$replications <- 17L
  settings$scenarios <- c("dh_aligned", "no_confounding")
  settings$output_dir <- "results/edited_script"
  direct <- env$configure_simulation(settings, root = project_dir)
  stopifnot(identical(direct$grid$ns, c(700L, 1300L)), direct$grid$replications == 17L,
    identical(direct$grid$scenarios, settings$scenarios),
    identical(direct$grid$out_dir, file.path(project_dir, settings$output_dir)),
    identical(direct$control$methods, settings$methods))
  overridden <- env$configure_simulation(settings,
    c("--replications", "2", "--ns", "120,240", "--dry-run"), project_dir)
  stopifnot(overridden$dry_run, overridden$grid$replications == 2L,
    identical(overridden$grid$ns, c(120L, 240L)),
    identical(overridden$grid$scenarios, settings$scenarios),
    overridden$grid$seed == settings$seed,
    identical(overridden$grid$out_dir, file.path(project_dir, settings$output_dir)),
    overridden$grid$export_excel, is.null(overridden$grid$resume_dir))
  # Reject decimal counts instead of silently truncating user input.
  for (args in list(c("--reps", "2.5"), c("--workers", "0"), c("--ns", "bad"),
                    c("--rbf", "3.2"), c("--reps"), c("--oops", "1"),
                    c("--reps", "2", "--replications", "3"), c("--gamma", "-1"),
                    c("--mode", "smoke"))) {
    result <- try(env$configure_simulation(settings, args, project_dir), silent = TRUE)
    stopifnot(inherits(result, "try-error"))
  }
  no_critic_ridge <- env$configure_simulation(settings, c("--gamma", "0"), project_dir)
  stopifnot(identical(no_critic_ridge$control$gamma_grid, 0))
  retained_settings <- settings
  retained_settings$keep_checkpoints <- TRUE
  retained_config <- env$configure_simulation(retained_settings, root = project_dir)
  stopifnot(identical(direct$grid$keep_checkpoints, FALSE),
            identical(retained_config$grid$keep_checkpoints, TRUE))
  # Absolute paths remain absolute; relative paths are independent of getwd().
  absolute <- file.path(project_dir, "results", "absolute_output")
  absolute_config <- env$configure_simulation(settings, c("--out", absolute), tempdir())
  stopifnot(identical(absolute_config$grid$out_dir, absolute))
  resume_path <- file.path("results", "2026-11-09_18-00-00")
  resumed_config <- env$configure_simulation(settings,
    c("--resume-dir", resume_path), project_dir)
  stopifnot(identical(resumed_config$grid$resume_dir, file.path(project_dir, resume_path)),
            identical(resumed_config$grid$out_dir, file.path(project_dir, settings$output_dir)))
  absolute_resume <- env$configure_simulation(settings,
    c("--resume-dir", absolute), tempdir())
  stopifnot(identical(absolute_resume$grid$resume_dir, absolute))
  # Inspecting the configuration has no filesystem or fitting side effects.
  dry_output <- capture.output(dry <- env$run_simulation_main(settings, "--dry-run", project_dir))
  stopifnot(dry$dry_run, dry$grid$replications == 17L, length(dry_output) > 0L)
  alias <- env$configure_simulation(settings, c("--reps", "3"), project_dir)
  stopifnot(alias$grid$replications == 3L)
  without_pdml <- settings
  without_pdml$methods <- "DH2020_X"
  stopifnot(inherits(try(env$configure_simulation(without_pdml, root = project_dir),
                        silent = TRUE), "try-error"))
  stopifnot(isTRUE(env$configure_simulation(settings, "--help", project_dir)$help))
  cat("Final-grid settings, overrides, output roots, explicit resume, and dry-run tests passed.\n")
}
