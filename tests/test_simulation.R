run_simulation_tests <- function(project_dir) {
  project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
  source(file.path(project_dir, "load_all.R"))
  old_options <- options(proximal_simulation.configure_only = TRUE)
  on.exit(options(old_options), add = TRUE)
  runner <- new.env(parent = globalenv())
  source(file.path(project_dir, "run_simulation.R"), local = runner)
  stopifnot(exists("simulation_settings", runner, inherits = FALSE),
            !exists("simulation_result", runner, inherits = FALSE))

  # These are implementation checks, not a coverage experiment. The two
  # scenarios exercise both matched and distinct DH/proximal causal targets.
  control <- simulation_control(outer_folds = 2L, inner_folds = 2L,
    n_rbf = 2L, conventional_n_rbf = 2L, tune = FALSE,
    include_known_bridges = TRUE)
  common <- list(ns = 200L, replications = 2L, scenarios = c("dh_aligned", "baseline"),
                 deltas = 0.5, seed = 619041L, control = control,
                 export_excel = FALSE, keep_checkpoints = TRUE)
  sequential_root <- tempfile("proximal-sequential-", tmpdir = tempdir())
  parallel_root <- tempfile("proximal-parallel-", tmpdir = tempdir())
  sequential_messages <- capture.output(sequential <- do.call(run_simulation_grid,
    c(common, list(workers = 1L, out_dir = sequential_root))), type = "message")
  sequential_dir <- sequential$out_dir
  stopifnot(nrow(sequential$failures) == 0L,
            all(sequential$raw$valid), all(sequential$summary$successful_replications == 2L),
            all(sequential$summary$replications == 2L),
            !any(c("n_requested", "n_success", "n_failed") %in% names(sequential$summary)),
            dirname(sequential_dir) == normalizePath(sequential_root, winslash = "/"),
            grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}_[0-9]{2}-[0-9]{2}-[0-9]{2}", basename(sequential_dir)),
            sum(grepl("replication=", sequential_messages, fixed = TRUE)) == 4L,
            any(grepl("Final wall runtime:", sequential_messages, fixed = TRUE)),
            nrow(sequential$replication_runtimes) == 4L,
            !any(sequential$replication_runtimes$resumed),
            all(sequential$replication_runtimes$replication_seconds >= 0),
            sequential$run_runtime$new_replications == 4L,
            sequential$run_runtime$total_runtime_seconds >= sequential$run_runtime$simulation_wall_seconds,
            !length(list.files(sequential_dir, pattern = "\\.csv$")),
            file.exists(file.path(sequential_dir, "run_metadata.rds")))

  collision_root <- tempfile("proximal-collision-", tmpdir = tempdir())
  fixed_time <- as.POSIXct("2026-11-09 00:00:00", tz = "UTC")
  first <- .sim_new_run_directory(collision_root, fixed_time)
  second <- .sim_new_run_directory(collision_root, fixed_time)
  stopifnot(basename(first) == "2026-11-09_08-00-00",
            basename(second) == "2026-11-09_08-00-00_001")

  # Assert inside actual replication workers that BLAS thread limits were
  # inherited before fitting. No production source files are changed.
  thread_names <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
  old_environment <- Sys.getenv(thread_names, unset = NA_character_)
  restore_environment <- function() {
    absent <- is.na(old_environment)
    if (any(absent)) Sys.unsetenv(thread_names[absent])
    if (any(!absent)) do.call(Sys.setenv, as.list(old_environment[!absent]))
  }
  on.exit(restore_environment(), add = TRUE)
  Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "3", MKL_NUM_THREADS = "4")
  expected_parent_environment <- Sys.getenv(thread_names)
  original_one <- get(".sim_execute_job", envir = globalenv())
  on.exit(assign(".sim_execute_job", original_one, envir = globalenv()), add = TRUE)
  checked_one <- local({
    original <- original_one
    function(job, settings) {
      stopifnot(all(Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                "MKL_NUM_THREADS")) == "1"))
      original(job, settings)
    }
  })
  assign(".sim_execute_job", checked_one, envir = globalenv())
  parallel_messages <- capture.output(parallel <- do.call(run_simulation_grid,
    c(common, list(workers = 2L, out_dir = parallel_root))), type = "message")
  assign(".sim_execute_job", original_one, envir = globalenv())
  stopifnot(identical(Sys.getenv(thread_names), expected_parent_environment),
            identical(sequential$signature, parallel$signature),
            nrow(parallel$failures) == 0L,
            sum(grepl("replication=", parallel_messages, fixed = TRUE)) == 4L)
  keep <- setdiff(names(sequential$raw), "replication_seconds")
  stopifnot(isTRUE(all.equal(sequential$raw[keep], parallel$raw[keep], tolerance = 0)))

  saved <- c(file.path(sequential_dir, "run_metadata.rds"),
    list.files(file.path(sequential_dir, "checkpoints"), full.names = TRUE))
  before <- tools::md5sum(saved)
  resumed <- do.call(run_simulation_grid,
    c(common, list(workers = 1L, out_dir = sequential_root, resume_dir = sequential_dir)))
  stopifnot(identical(sequential$raw, resumed$raw),
            identical(sequential$summary, resumed$summary),
            resumed$out_dir != sequential$out_dir,
            identical(before, tools::md5sum(saved)),
            all(resumed$replication_runtimes$resumed),
            resumed$run_runtime$resumed_replications == 4L,
            resumed$run_runtime$new_replications == 0L,
            identical(sequential$replication_runtimes$replication_seconds,
                      resumed$replication_runtimes$replication_seconds))
  mismatch <- common
  mismatch$replications <- 3L
  rejected <- try(do.call(run_simulation_grid,
    c(mismatch, list(workers = 1L, out_dir = sequential_root, resume_dir = sequential_dir))), silent = TRUE)
  stopifnot(inherits(rejected, "try-error"),
    grepl("different configuration", as.character(rejected), fixed = TRUE),
    identical(before, tools::md5sum(saved)))

  # Completed runs retain only final artifacts unless checkpoint retention was
  # explicitly requested. No smoke/test output enters the user's results folder.
  finished <- common
  finished$keep_checkpoints <- FALSE
  finished$replications <- 1L
  finished$scenarios <- "dh_aligned"
  finished$export_excel <- TRUE
  no_cache <- do.call(run_simulation_grid,
    c(finished, list(workers = 1L, out_dir = tempfile("proximal-complete-"))))
  stopifnot(!dir.exists(file.path(no_cache$out_dir, "checkpoints")),
            setequal(list.files(no_cache$out_dir, all.files = TRUE, no.. = TRUE),
                     c("simulation_results.xlsx", "PDML_replications_n200.xlsx")),
            identical(normalizePath(no_cache$workbook_file, winslash = "/"),
                      paste0(no_cache$out_dir, "/simulation_results.xlsx")))

  raw <- sequential$raw
  dh <- grepl("DH2020", raw$method, fixed = TRUE)
  aligned <- raw$scenario == "dh_aligned"
  baseline <- raw$scenario == "baseline"
  stopifnot(any(dh), all(raw$same_as_proximal_target[aligned]),
    all(raw$estimand_family[!dh] == "natural_treatment_coupled"),
    all(startsWith(raw$estimand_family[dh], "DH_redraw_given_")),
    any(!raw$same_as_proximal_target[dh & baseline & raw$target == "theta"]))
  for (scenario in unique(raw$scenario)) {
    cfg <- simulation_scenarios(scenario)[[1L]]
    for (method in c("DH2020_X", "Oracle_DH2020_U")) {
      adjustment <- switch(method, DH2020_X = "X", DH2020_proxies = c("X", "Z", "W"),
                           Oracle_DH2020_U = c("X", "Z", "W", "U"))
      rows <- raw$scenario == scenario & raw$method == method
      expected <- truth_diaz_hejazi(0.5, cfg, adjustment)
      stopifnot(all(abs(raw$truth[rows] - unname(expected[raw$target[rows]])) < 1e-12))
    }
  }
  cat("Simulation timestamp/collision, per-replication progress, runtime, PSOCK determinism, read-only resume, final-only output, and target-family tests passed.\n")
}
