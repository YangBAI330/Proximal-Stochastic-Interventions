#!/usr/bin/env Rscript
# ONE-SCRIPT ENTRY POINT: edit the settings below, then source this file in R/
# RStudio or run `Rscript run_simulation.R`.
# Each invocation creates a new timestamped folder under output_dir, including
# an Excel report and replication/total runtimes. Paths are project-relative.

simulation_settings <- list(
  sample_sizes = c(500L, 1000L, 2000L), # n denotes sample size only
  replications = 1000L,               # independent datasets per scenario/sample size
  scenarios = c("dh_aligned", "nonlinear"), # primary and nonlinear sensitivity
  methods = c("PDML_minimax_RKHS", "DH2020_X",
              "Oracle_known_bridges", "Oracle_DH2020_U"),
  deltas = 0.5,
  workers = 6L,                       # independent CPU workers; set 1L for serial
  seed = 304001L,                      # keep pilot and final seed streams separate
  output_dir = "results",            # parent directory; a timestamp is appended
  resume_dir = NULL,                  # prior checkpoint folder; keep same run settings
  export_excel = TRUE,
  keep_checkpoints = FALSE,          # TRUE retains completed-run checkpoints too
  outer_folds = 5L,
  inner_folds = 3L,
  bridge_kernel = "nystrom",          # Gaussian RKHS; "feature" is the legacy basis
  degree = 2L,                        # polynomial part of the additive kernel
  bandwidth = 1.5,
  n_rbf = "auto",                     # Gaussian RKHS landmarks; or an integer
  conventional_n_rbf = "auto",
  lambda_multipliers = c(0.001, 0.1, 10),
  gamma_grid = 0.01
)

# OPTIONAL COMMAND-LINE OVERRIDES (individual flags override the settings above):
# Rscript run_simulation.R --dry-run
# Rscript run_simulation.R --ns 500,1000,2000 --replications 1000 --workers 6
# Rscript run_simulation.R --ns 2000 --replications 1000 --out results
# Rscript run_simulation.R --resume-dir results/2026-11-09_18-00-00
# Rscript run_simulation.R --help

# Some Windows launchers inherit the Unix-only C.UTF-8 locale. Repair only that
# unsupported case so UTF-8 project paths work; preserve valid user locales.
if (.Platform$OS.type == "windows" &&
    any(Sys.getenv(c("LC_ALL", "LC_CTYPE", "LANG")) == "C.UTF-8") &&
    !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE))
}

simulation_script_root <- function(filename = "run_simulation.R") {
  paths <- vapply(sys.frames(), function(frame) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1L && !is.na(path)) path else ""
  }, character(1))
  paths <- paths[nzchar(paths) & basename(paths) == filename]
  if (length(paths)) return(dirname(normalizePath(tail(paths, 1L),
    winslash = "/", mustWork = TRUE)))
  args <- commandArgs(trailingOnly = FALSE)
  paths <- sub("^--file=", "", args[grepl("^--file=", args)])
  paths <- paths[basename(paths) == filename]
  if (length(paths)) return(dirname(normalizePath(paths[1L],
    winslash = "/", mustWork = TRUE)))
  root <- getOption("proximal_simulation.root", getwd())
  if (!file.exists(file.path(root, "load_all.R"))) {
    stop("Cannot locate the project. Source run_simulation.R by its full path.")
  }
  normalizePath(root, winslash = "/", mustWork = TRUE)
}

simulation_usage <- function() {
  cat("Usage: Rscript run_simulation.R [options]\n",
    "With no options, run the editable simulation_settings at the top of this file.\n",
    " --ns 500,1000,2000 --replications 1000  Sample sizes and replications per cell\n",
    " --reps is a compatibility alias for --replications\n",
    " --scenarios dh_aligned,nonlinear --deltas 0.5\n",
    " --workers 4 --seed 304001 --out results\n",
    " --resume-dir results/YYYY-MM-DD_HH-MM-SS  Reuse a prior run's checkpoints\n",
    " --rbf auto|N --conventional-rbf auto|N --folds 5 --inner-folds 3\n",
    " --lambda-multipliers 0.001,0.1,10 --gamma 0.01\n",
    " --dry-run                    Print resolved settings without fitting\n",
    " --help                       Show this message\n",
    "Every invocation, including resume, creates a timestamped folder under --out.\n",
    "Resume requires the same design, seed, and fitting code as the prior run.\n",
    "R prints every replication runtime and the final wall runtime.\n",
    "Relative paths are resolved against the project directory.\n", sep = "")
}

configure_simulation <- function(settings, args = character(), root = getwd()) {
  value_options <- c("workers", "replications", "ns", "scenarios", "deltas",
    "seed", "out", "rbf", "lambda-multipliers", "gamma", "conventional-rbf",
    "folds", "inner-folds", "resume-dir")
  options <- list()
  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("--help", "-h")) return(list(help = TRUE))
    if (arg == "--dry-run") {
      options$dry_run <- TRUE
      i <- i + 1L
      next
    }
    key <- sub("^--", "", arg)
    if (key == "reps") key <- "replications"
    if (!startsWith(arg, "--") || !key %in% value_options) stop("Unknown option: ", arg)
    if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value for ", arg)
    if (!is.null(options[[key]])) stop("Repeated option: ", arg)
    options[[key]] <- args[i + 1L]
    i <- i + 2L
  }
  get_value <- function(key, default) if (is.null(options[[key]])) default else options[[key]]
  numbers <- function(value, label, integer = FALSE, minimum = -Inf, scalar = FALSE) {
    values <- if (is.character(value)) strsplit(value, ",", fixed = TRUE)[[1L]] else value
    values <- suppressWarnings(as.numeric(values))
    if (!length(values) || any(!is.finite(values)) || any(values < minimum) ||
        (scalar && length(values) != 1L) ||
        (integer && any(values != floor(values) | values > .Machine$integer.max))) {
      stop("Invalid ", label, ": expected ", if (scalar) "one " else "",
        if (integer) "integer" else "finite number", if (!scalar) "(s)",
        if (is.finite(minimum)) paste0(" >= ", minimum) else "", ".")
    }
    if (integer) as.integer(values) else values
  }
  feature_count <- function(value, label) {
    if (identical(value, "auto")) "auto" else numbers(value, label, TRUE, 0, TRUE)
  }
  chosen <- settings
  scenario_value <- get_value("scenarios", chosen$scenarios)
  scenarios <- unique(trimws(unlist(strsplit(scenario_value, ",", fixed = TRUE))))
  if (!length(scenarios) || any(!nzchar(scenarios))) stop("Specify at least one scenario.")
  out <- get_value("out", chosen$output_dir)
  if (length(out) != 1L || !is.character(out) || !nzchar(out)) stop("Invalid output directory.")
  out <- path.expand(out)
  if (!grepl("^([A-Za-z]:[/\\\\]|[/\\\\])", out)) out <- file.path(root, out)
  resume_dir <- get_value("resume-dir", chosen$resume_dir)
  if (!is.null(resume_dir)) {
    if (!is.character(resume_dir) || length(resume_dir) != 1L ||
        is.na(resume_dir) || !nzchar(resume_dir)) stop("Invalid resume directory.")
    resume_dir <- path.expand(resume_dir)
    if (!grepl("^([A-Za-z]:[/\\\\]|[/\\\\])", resume_dir))
      resume_dir <- file.path(root, resume_dir)
  }
  grid <- list(
    ns = unique(numbers(get_value("ns", chosen$sample_sizes), "sample sizes", TRUE, 50)),
    replications = numbers(get_value("replications", chosen$replications), "replications", TRUE, 1, TRUE),
    scenarios = scenarios,
    deltas = unique(numbers(get_value("deltas", chosen$deltas), "deltas")),
    workers = numbers(get_value("workers", chosen$workers), "workers", TRUE, 1, TRUE),
    seed = numbers(get_value("seed", chosen$seed), "seed", TRUE, 1, TRUE),
    out_dir = out,
    resume_dir = resume_dir,
    export_excel = isTRUE(chosen$export_excel),
    keep_checkpoints = isTRUE(chosen$keep_checkpoints))
  if (grid$seed >= 2e9) stop("seed must be less than 2e9.")
  control <- list(
    outer_folds = numbers(get_value("folds", chosen$outer_folds), "outer folds", TRUE, 2, TRUE),
    inner_folds = numbers(get_value("inner-folds", chosen$inner_folds), "inner folds", TRUE, 2, TRUE),
    bridge_kernel = match.arg(chosen$bridge_kernel, c("nystrom", "feature")),
    degree = numbers(chosen$degree, "polynomial degree", TRUE, 0, TRUE),
    bandwidth = numbers(chosen$bandwidth, "kernel bandwidth", minimum = 0, scalar = TRUE),
    n_rbf = feature_count(get_value("rbf", chosen$n_rbf), "rbf count"),
    conventional_n_rbf = feature_count(get_value("conventional-rbf", chosen$conventional_n_rbf), "conventional rbf count"),
    lambda_multipliers = numbers(get_value("lambda-multipliers", chosen$lambda_multipliers), "lambda multipliers", minimum = 0),
    gamma_grid = numbers(get_value("gamma", chosen$gamma_grid), "critic penalties", minimum = 0),
    methods = chosen$methods)
  if (!is.character(control$methods) || !length(control$methods) ||
      anyNA(control$methods) || anyDuplicated(control$methods) ||
      any(!control$methods %in% c("PDML_minimax_RKHS", "DH2020_X",
        "Oracle_known_bridges", "Oracle_DH2020_U")))
    stop("Select methods from PDML_minimax_RKHS, DH2020_X, Oracle_known_bridges, Oracle_DH2020_U.")
  if (grid$export_excel && !"PDML_minimax_RKHS" %in% control$methods)
    stop("Include PDML_minimax_RKHS to create the requested per-sample-size workbooks.")
  if (control$degree > 4L || control$bandwidth <= 0) {
    stop("Polynomial degree must be between 0 and 4; kernel bandwidth must be positive.")
  }
  if (any(control$lambda_multipliers <= 0)) {
    stop("Bridge penalties must be positive; critic penalties may be zero.")
  }
  if (control$outer_folds > min(grid$ns) ||
      control$inner_folds > min(grid$ns) - ceiling(min(grid$ns) / control$outer_folds)) {
    stop("Too many folds for the smallest training sample.")
  }
  list(help = FALSE, dry_run = isTRUE(options$dry_run), grid = grid,
       control = control, root = root)
}

run_simulation_main <- function(settings = simulation_settings, args = character(),
                                root = simulation_script_root()) {
  config <- configure_simulation(settings, args, root)
  if (isTRUE(config$help)) {
    simulation_usage()
    return(invisible(NULL))
  }
  cat("Resolved simulation settings:\n")
  print(config[c("grid", "control")])
  if (config$dry_run) return(invisible(config))
  source(file.path(root, "load_all.R"))
  config$grid$control <- do.call(simulation_control, config$control)
  answer <- do.call(run_simulation_grid, config$grid)
  print(answer$summary[answer$summary$target %in% c("PIIE", "PIDE", "PIE"),
    c("scenario", "n", "method", "target", "replications", "bias", "coverage", "coverage_mcse", "failed_replications")],
    row.names = FALSE)
  cat("Results folder:", answer$out_dir, "\n")
  if (!is.null(answer$workbook_file)) cat("Excel report:", answer$workbook_file, "\n")
  cat(sprintf("Final wall runtime: %.3f seconds.\n", answer$elapsed_seconds))
  invisible(answer)
}

# This option is for automated tests and programmatic configuration only.
if (!isTRUE(getOption("proximal_simulation.configure_only", FALSE))) {
  .simulation_root <- simulation_script_root()
  .simulation_is_sourced <- any(vapply(sys.frames(), function(frame) {
    is.character(frame$ofile) && length(frame$ofile) == 1L &&
      basename(frame$ofile) == "run_simulation.R"
  }, logical(1)))
  .simulation_args <- if (.simulation_is_sourced) character() else commandArgs(trailingOnly = TRUE)
  simulation_result <- run_simulation_main(simulation_settings, .simulation_args, .simulation_root)
  rm(.simulation_root, .simulation_is_sourced, .simulation_args)
}
