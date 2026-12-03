run_reporting_tests <- function(project_dir) {
  source(file.path(project_dir, "R", "reporting.R"), local = environment())
  ensure_simulation_reporting(install = FALSE)
  methods <- c("PDML_minimax_RKHS", "Oracle_known_bridges", "DH2020_X", "Oracle_DH2020_U")
  raw <- expand.grid(scenario = c("dh_aligned", "baseline"), n = c(500L, 2000L),
    replicate = 1:3, method = methods, target = c("PIIE", "PIDE", "PIE", "psi", "theta", "mu"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  raw$delta <- .5
  dataset_id <- as.integer(interaction(raw$scenario, raw$n, raw$replicate, drop = TRUE))
  raw$data_seed <- dataset_id + 10L
  raw$fit_seed <- dataset_id + 20L
  raw$truth <- unname(c(PIIE = .05, PIDE = .14, PIE = .19, psi = 1.35,
    theta = 1.30, mu = 1.16)[raw$target])
  # Conventional methods can target a different mediation functional. Retain
  # each method's own truth rather than substituting the PDML target.
  raw$truth[raw$method %in% c("DH2020_X", "Oracle_DH2020_U")] <-
    raw$truth[raw$method %in% c("DH2020_X", "Oracle_DH2020_U")] + .02
  raw$estimate <- raw$truth + (raw$replicate - 2) * .01
  raw$se <- .01
  raw$lower <- raw$estimate - 1.96 * raw$se
  raw$upper <- raw$estimate + 1.96 * raw$se
  raw$error <- raw$estimate - raw$truth
  raw$valid <- TRUE
  failed <- raw$scenario == "baseline" & raw$n == 2000L & raw$replicate == 3 &
    raw$method == "PDML_minimax_RKHS" & raw$target == "PIDE"
  raw[failed, c("estimate", "se", "lower", "upper", "error")] <- NA_real_
  raw$valid[failed] <- FALSE
  raw$covered <- raw$lower <= raw$truth & raw$upper >= raw$truth
  raw$replication_seconds <- c(1.125, 0, 2.5)[raw$replicate]
  groups <- split(raw, interaction(raw$scenario, raw$n, raw$method, raw$target, drop = TRUE))
  summary <- do.call(rbind, lapply(groups, function(z) data.frame(
    scenario = z$scenario[1], n = z$n[1], delta = .5, method = z$method[1],
    target = z$target[1], truth = z$truth[1], n_requested = 3L,
    n_success = sum(z$valid), n_failed = sum(!z$valid),
    bias = mean(z$error, na.rm = TRUE), rmse = sqrt(mean(z$error^2, na.rm = TRUE)),
    empirical_sd = sd(z$estimate, na.rm = TRUE), mean_se = mean(z$se, na.rm = TRUE),
    coverage = mean(z$covered, na.rm = TRUE), coverage_mcse = 0)))
  replication_runtimes <- expand.grid(scenario = c("dh_aligned", "baseline"),
    n = c(500L, 2000L), replicate = 1:3, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  replication_runtimes$job_id <- paste0("job_", seq_len(nrow(replication_runtimes)))
  replication_runtimes$delta <- .5
  replication_runtimes$data_seed <- seq_len(nrow(replication_runtimes)) + 10L
  replication_runtimes$fit_seed <- seq_len(nrow(replication_runtimes)) + 20L
  replication_runtimes$replication_seconds <- c(1.125, 0, 2.5)[replication_runtimes$replicate]
  replication_runtimes$invocation_seconds <- replication_runtimes$replication_seconds + .01
  replication_runtimes$resumed <- FALSE
  replication_runtimes$failed_methods <- as.integer(replication_runtimes$scenario == "baseline" &
    replication_runtimes$n == 2000L & replication_runtimes$replicate == 3L)
  run_runtime <- data.frame(invocation_id = "2026-11-09_17-00-00",
    started_at = "2026-11-09 17:00:00", completed_at = "2026-11-09 17:00:03",
    timezone = "Asia/Shanghai", requested_replications = 12L, new_replications = 12L,
    resumed_replications = 0L, workers = 2L, simulation_wall_seconds = 2.6,
    total_runtime_seconds = 3.125, sum_replication_seconds = 14.5,
    output_directory = "results/test", resumed_from = NA_character_)
  metadata <- list(specification = list(ns = c(500L, 2000L), reps = 3L,
    scenarios = c("dh_aligned", "baseline"), control = list(methods = methods),
    source_hashes = c("R/reporting.R" = "0123456789abcdef")), signature = "test-signature",
    session_info = "R test session", policy_diagnostics = data.frame(
      scenario = "baseline", method = "DH2020_X", target = "theta", finite_second_moment = FALSE),
    failures = data.frame(scenario = "baseline", n = 2000L, replicate = 3L,
      method = "PDML_minimax_RKHS", fold = 1L, error = "intentional fixture failure"))
  out_dir <- tempfile("simulation-export-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  result <- export_simulation_study(summary, raw, replication_runtimes, run_runtime, out_dir, metadata)
  path <- result$path
  stopifnot(setequal(list.files(out_dir), c("simulation_results.xlsx",
    "PDML_replications_n500.xlsx", "PDML_replications_n2000.xlsx")),
    identical(result$run_runtime$total_runtime_seconds, 3.125),
    identical(openxlsx::getSheetNames(path), c("Summary", "Effect estimates", "Replication runtimes", "Run info",
      "Settings", "Source hashes", "R session", "Policy diagnostics", "Failures")))
  read_table <- function(path, sheet, row) {
    if (requireNamespace("readxl", quietly = TRUE)) {
      as.data.frame(readxl::read_excel(path, sheet = sheet, skip = row - 1L),
        stringsAsFactors = FALSE)
    } else openxlsx::read.xlsx(path, sheet = sheet, startRow = row, check.names = FALSE)
  }
  persisted <- read_table(path, "Summary", 7L)
  stopifnot(nrow(persisted) == 48L, setequal(unique(persisted$method), methods),
    setequal(unique(persisted$target), c("PIIE", "PIDE", "PIE")),
    identical(names(persisted)[1:5], c("scenario", "n", "replications", "method", "target")),
    all(persisted$replications == 3), sum(persisted$failed_replications) == 1L,
    !any(c("n_requested", "n_success", "n_failed") %in% names(persisted)),
    is.numeric(persisted$coverage), persisted$scenario[1] == "dh_aligned",
    persisted$method[1] == "PDML_minimax_RKHS", persisted$target[1] == "PIIE",
    isTRUE(all.equal(persisted$mean_estimate, persisted$truth + persisted$bias)))
  plotted <- read_table(path, "Effect estimates", 6L)
  stopifnot(nrow(plotted) == 144L, setequal(unique(plotted$method), methods),
    setequal(unique(plotted$target), c("PIE", "PIIE", "PIDE")),
    identical(names(plotted), c("scenario", "n", "replication", "delta", "method",
      "target", "estimate", "truth", "error", "valid", "data_seed", "fit_seed")),
    sum(!as.logical(plotted$valid)) == 1L, sum(is.na(plotted$estimate)) == 1L,
    plotted$scenario[1] == "dh_aligned", plotted$method[1] == "PDML_minimax_RKHS",
    plotted$target[1] == "PIE")
  source_effects <- raw[raw$target %in% c("PIE", "PIIE", "PIDE"), ]
  names(source_effects)[names(source_effects) == "replicate"] <- "replication"
  key <- function(x) do.call(paste, c(x[c("scenario", "n", "replication", "delta",
                                         "method", "target")], sep = "|"))
  source_effects <- source_effects[match(key(plotted), key(source_effects)), ]
  stopifnot(!anyNA(source_effects$method))
  for (column in c("estimate", "truth", "data_seed", "fit_seed"))
    stopifnot(isTRUE(all.equal(plotted[[column]], source_effects[[column]], tolerance = 1e-12)))
  stopifnot(isTRUE(all.equal(plotted$error, source_effects$estimate - source_effects$truth,
    tolerance = 1e-12)), identical(as.logical(plotted$valid), source_effects$valid))
  duplicate_effect <- rbind(raw, raw[raw$target == "PIE", ][1L, ])
  stopifnot(inherits(try(.report_effect_estimates(duplicate_effect), silent = TRUE), "try-error"))
  stale_error <- raw
  stale_error$error <- 999
  recomputed <- .report_effect_estimates(stale_error)
  stopifnot(isTRUE(all.equal(recomputed$error,
    recomputed$estimate - recomputed$truth, tolerance = 1e-12)))
  persisted_times <- read_table(path, "Replication runtimes", 6L)
  stopifnot(nrow(persisted_times) == 12L,
    setequal(persisted_times$replication, 1:3),
    sum(persisted_times$replication_seconds == 0) == 4,
    sum(persisted_times$replication_seconds) == 14.5)
  settings <- read_table(path, "Settings", 6L)
  stopifnot(all(c("sample_sizes", "replications", "run_signature") %in% settings$setting))
  failure <- read_table(path, "Failures", 6L)
  stopifnot(nrow(failure) == 1L, failure$error == "intentional fixture failure")
  for (n in c(500L, 2000L)) {
    file <- file.path(out_dir, paste0("PDML_replications_n", n, ".xlsx"))
    stopifnot(identical(openxlsx::getSheetNames(file),
      c("PDML estimates", "Replication runtimes", "Run info")))
    estimates <- read_table(file, "PDML estimates", 7L)
    times <- read_table(file, "Replication runtimes", 6L)
    stopifnot(nrow(estimates) == 36L, all(estimates$n == n),
      all(estimates$method == "PDML_minimax_RKHS"), nrow(times) == 6L,
      sum(!as.logical(estimates$valid)) == as.integer(n == 2000L))
    if (n == 2000L) stopifnot(sum(is.na(estimates$estimate)) == 1L)
  }
  saved_time <- function(file, sheet) openxlsx::read.xlsx(file, sheet, rows = 4L, cols = 2L,
    colNames = FALSE)[1L, 1L]
  for (i in seq_along(result$paths)) stopifnot(is.numeric(saved_time(result$paths[i],
    if (i == 1) "Summary" else "PDML estimates")),
    saved_time(result$paths[i], if (i == 1) "Summary" else "PDML estimates") == 3.125)
  metadata$runtime_started <- proc.time()[["elapsed"]] - 1
  stamped <- export_simulation_study(summary, raw, replication_runtimes, run_runtime, out_dir, metadata)
  stopifnot(stamped$run_runtime$total_runtime_seconds >= 1,
    grepl("initial Excel exports", stamped$run_runtime$runtime_scope, fixed = TRUE))
  for (i in seq_along(stamped$paths)) stopifnot(abs(saved_time(stamped$paths[i],
    if (i == 1) "Summary" else "PDML estimates") - stamped$run_runtime$total_runtime_seconds) < 1e-12)
  metadata$runtime_started <- NULL
  run_runtime$total_runtime_seconds <- NA_real_
  replication_runtimes$invocation_seconds <- NA_real_
  historical <- export_simulation_study(summary, raw, replication_runtimes, run_runtime, out_dir, metadata)
  times <- read_table(historical$path, "Replication runtimes", 6L)
  stopifnot(all(is.na(times$invocation_seconds)))
  info <- openxlsx::read.xlsx(historical$path, "Run info", startRow = 4L)
  missing_total <- info[info$Field == "total_runtime_seconds", ]
  stopifnot(is.na(missing_total$Value), grepl("Not recorded", missing_total$Definition, fixed = TRUE))
  wrong <- summary
  wrong$method[1] <- "Conventional_DR_X"
  stopifnot(inherits(try(export_simulation_study(wrong, raw, replication_runtimes,
    run_runtime, out_dir), silent = TRUE), "try-error"))
  duplicated <- rbind(replication_runtimes, replication_runtimes[1L, ])
  stopifnot(inherits(try(export_simulation_study(summary, raw, duplicated,
    run_runtime, out_dir), silent = TRUE), "try-error"))
  cat("Compact Excel reporting tests passed: exact file/method sets, genuine all-method effect records, sample-size files, failures, replication naming, and shared final runtimes.\n")
  invisible(TRUE)
}
