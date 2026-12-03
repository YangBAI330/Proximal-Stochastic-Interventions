# Reproducible, resumable Monte Carlo runner; base R only.
# The simulation truth is introduced AFTER fitting, only for evaluation.

simulation_scenarios <- function(names = c("baseline", "nonlinear")) {
  available <- list(
    # Chosen for target alignment AND finite second moments of all DH ratios.
    # Retain the prespecified am=.15 from the prior design. Check moment
    # conditions again using the current U->X loading before any simulation.
    dh_aligned = dgp_config(yam = 0, am = 0.15),
    dh_aligned_no_confounding = dgp_config(yam = 0, am = 0.15, az = 0, confounding = FALSE),
    baseline = dgp_config(),
    # Nonpolynomial terms in both M and Y: change rho from the primary.
    nonlinear = dgp_config(yam = 0, am = 0.15, rho = 1),
    weak_proxy = dgp_config(tau_z = 1, tau_w = 1),
    no_confounding = dgp_config(az = 0, confounding = FALSE),
    mediated_null = dgp_config(am = 0, m_sin_a = 0),
    deterministic = dgp_config(policy = "constant", p = 1, noise_scale = 0)
  )
  if (any(!names %in% base::names(available))) {
    stop("Unknown scenario. Available: ", paste(base::names(available), collapse = ", "))
  }
  available[names]
}

simulation_method_names <- function(control) {
  control$methods
}

simulation_policy_diagnostics <- function(configs, deltas, control) {
  rows <- list()
  for (scenario in names(configs)) for (delta in deltas) {
    cfg <- configs[[scenario]]
    proximal <- policy_moment_diagnostics(delta, cfg)
    proximal$method <- "Proximal_treatment_bridge"
    proximal$scenario <- scenario
    proximal$delta <- delta
    rows[[length(rows) + 1L]] <- proximal
    if (isTRUE(control$include_diaz_hejazi)) {
      adjustments <- list(DH2020_X = "X", DH2020_proxies = c("X", "Z", "W"),
        Oracle_DH2020_U = c("X", "Z", "W", "U"))
      adjustments <- adjustments[intersect(names(adjustments), control$methods)]
      for (method in names(adjustments)) {
        one <- dh_policy_moment_diagnostics(delta, cfg, adjustments[[method]])
        one$method <- method
        one$scenario <- scenario
        one$delta <- delta
        rows[[length(rows) + 1L]] <- one
      }
    }
  }
  .sim_bind(rows)
}

# Stable numeric hash: arithmetic is in double precision, below 2^53.
# This does not depend on job ordering or worker scheduling. The modulus
# leaves headroom below .Machine$integer.max for fold/map seed offsets.
simulation_seed <- function(base, ...) {
  text <- paste(..., sep = "|", collapse = "|")
  value <- as.double(base) %% 2147000000
  for (byte in utf8ToInt(text)) value <- (value * 131 + byte) %% 2147000000
  as.integer(value + 1)
}

.sim_signature <- function(object) {
  path <- tempfile("simulation-signature-", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path, version = 2)
  unname(tools::md5sum(path))
}

.sim_source_hashes <- function(root) {
  paths <- sort(c(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE),
                  file.path(root, "load_all.R")))
  hashes <- tools::md5sum(paths)
  names(hashes) <- substring(paths, nchar(root) + 2L)
  hashes
}

.sim_atomic_rds <- function(object, path) {
  temp <- tempfile(".checkpoint-", tmpdir = dirname(path), fileext = ".rds")
  on.exit(unlink(temp), add = TRUE)
  saveRDS(object, temp, version = 2)
  # On Windows file.rename() does not replace an existing file. Existing
  # checkpoint writes occur only for an exact matching run configuration.
  if (.Platform$OS.type == "windows" && file.exists(path)) unlink(path)
  if (!file.rename(temp, path)) stop("Cannot commit checkpoint: ", path)
  invisible(path)
}

.sim_atomic_csv <- function(object, path) {
  temp <- tempfile(".table-", tmpdir = dirname(path), fileext = ".csv")
  on.exit(unlink(temp), add = TRUE)
  write.csv(object, temp, row.names = FALSE, na = "")
  if (.Platform$OS.type == "windows" && file.exists(path)) unlink(path)
  if (!file.rename(temp, path)) stop("Cannot commit CSV: ", path)
  invisible(path)
}

.sim_bind <- function(tables, empty = data.frame()) {
  tables <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, tables)
  if (!length(tables)) return(empty)
  columns <- unique(unlist(lapply(tables, names), use.names = FALSE))
  tables <- lapply(tables, function(x) {
    for (column in setdiff(columns, names(x))) x[[column]] <- NA
    x[, columns, drop = FALSE]
  })
  rownames_out <- do.call(rbind, tables)
  rownames(rownames_out) <- NULL
  rownames_out
}

.sim_add_job <- function(table, job) {
  if (!is.data.frame(table) || !nrow(table)) return(data.frame())
  table$scenario <- job$scenario
  table$n <- job$n
  table$delta <- job$delta
  table$replicate <- job$replicate
  table$data_seed <- job$data_seed
  table$fit_seed <- job$fit_seed
  table
}

.sim_timestamp <- function(time = Sys.time()) {
  format(time, "%Y-%m-%d_%H-%M-%S", tz = "Asia/Shanghai")
}

# dir.create is the reservation: concurrent starts in the same second never
# reuse one another's output directory. All new/resumed invocations get a folder.
.sim_new_run_directory <- function(output_root, time = Sys.time()) {
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  output_root <- normalizePath(output_root, winslash = "/", mustWork = TRUE)
  stamp <- .sim_timestamp(time)
  for (suffix in 0:9999) {
    name <- paste0(stamp, if (suffix) sprintf("_%03d", suffix) else "")
    path <- file.path(output_root, name)
    if (dir.create(path, showWarnings = FALSE)) return(path)
    if (!dir.exists(path)) stop("Cannot create run directory: ", path)
  }
  stop("Cannot reserve a unique timestamped run directory.")
}

.sim_job_identity <- function(job) job[setdiff(names(job), "checkpoint")]

.sim_execute_job <- function(job, settings) {
  started <- proc.time()[["elapsed"]]
  result <- .simulation_one(job, settings)
  result$invocation_seconds <- proc.time()[["elapsed"]] - started
  result
}

.sim_runtime_row <- function(result, job) {
  data.frame(job_id = job$id, scenario = job$scenario, n = job$n,
    delta = job$delta, replicate = job$replicate, data_seed = job$data_seed,
    fit_seed = job$fit_seed, replication_seconds = result$elapsed_seconds,
    invocation_seconds = result$invocation_seconds,
    resumed = isTRUE(result$resumed),
    failed_methods = if (nrow(result$failures)) length(unique(result$failures$method)) else 0L,
    stringsAsFactors = FALSE)
}

.sim_progress <- function(result, job, completed, total) {
  message(sprintf("[%d/%d] %s | n=%d | delta=%g | replication=%d | runtime=%.3f s%s",
    completed, total, job$scenario, job$n, job$delta, job$replicate,
    result$elapsed_seconds,
    if (isTRUE(result$resumed)) sprintf(" (resumed; read/copy %.3f s)", result$invocation_seconds)
    else ""))
  flush.console()
}

# Dispatch individual replications, rather than chunks, so the parent console
# reports every completion immediately. Results are restored to job order.
.sim_parallel_jobs <- function(cluster, jobs, settings, progress = TRUE) {
  count <- length(jobs)
  results <- vector("list", count)
  send <- getFromNamespace("sendCall", "parallel")
  receive <- getFromNamespace("recvOneResult", "parallel")
  initial <- min(length(cluster), count)
  submit <- function(worker, index) {
    send(cluster[[worker]], .sim_execute_job,
      list(job = jobs[[index]], settings = settings), tag = index)
  }
  for (i in seq_len(initial)) submit(i, i)
  next_job <- initial + 1L
  for (completed in seq_len(count)) {
    answer <- receive(cluster)
    if (inherits(answer$value, "try-error")) stop("Replication worker failed: ", answer$value)
    index <- as.integer(answer$tag)
    results[[index]] <- answer$value
    if (isTRUE(progress)) .sim_progress(answer$value, jobs[[index]], completed, count)
    if (next_job <= count) {
      submit(answer$node, next_job)
      next_job <- next_job + 1L
    }
  }
  results
}

.simulation_one <- function(job, settings) {
  checkpoint_source <- job$checkpoint
  if (!file.exists(checkpoint_source) && !is.null(settings$resume_dir)) {
    checkpoint_source <- file.path(settings$resume_dir, "checkpoints", basename(job$checkpoint))
  }
  if (file.exists(checkpoint_source)) {
    old <- readRDS(checkpoint_source)
    if (!identical(old$signature, settings$signature) ||
        !identical(.sim_job_identity(old$job), .sim_job_identity(job)))
      stop("Checkpoint identity mismatch: ", checkpoint_source)
    old$job <- job
    if (!file.exists(job$checkpoint)) .sim_atomic_rds(old, job$checkpoint)
    old$resumed <- TRUE
    return(old)
  }
  start <- proc.time()[["elapsed"]]
  cfg <- settings$configs[[job$scenario]]
  fit <- tryCatch({
    dat <- simulate_stochastic_dgp(job$n, cfg, seed = job$data_seed,
                                   include_latent = settings$control$include_oracle_u)
    estimate_crossfit(dat, job$delta, cfg, settings$control,
                      seed = job$fit_seed, retain_scores = FALSE)
  }, error = function(e) e)
  if (inherits(fit, "error")) {
    estimates <- expand.grid(method = simulation_method_names(settings$control),
      target = c("psi", "theta", "mu", "PIIE", "PIDE", "PIE"),
      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    for (name in c("estimate", "se", "lower", "upper")) estimates[[name]] <- NA_real_
    estimates$inference <- TRUE
    failures <- data.frame(method = simulation_method_names(settings$control),
      fold = NA_integer_, error = conditionMessage(fit), stringsAsFactors = FALSE)
    diagnostics <- cv <- conventional_diagnostics <- targeting_diagnostics <- data.frame()
  } else {
    estimates <- fit$estimates
    failures <- fit$failures
    diagnostics <- fit$diagnostics
    cv <- fit$cv_table
    conventional_diagnostics <- fit$conventional_diagnostics
    targeting_diagnostics <- fit$targeting_diagnostics
  }
  truth <- truth_stochastic_dgp(job$delta, cfg)
  estimates$truth <- unname(truth[estimates$target])
  estimates$estimand_family <- "natural_treatment_coupled"
  estimates$same_as_proximal_target <- TRUE
  # DH's redraw policy changes its causal target when interactions are present.
  # Each method is evaluated against its OWN structural truth, never a target
  # mismatch masquerading as failure from hidden confounding.
  for (method in unique(estimates$method[grepl("DH2020", estimates$method, fixed = TRUE)])) {
    adjust <- switch(method, DH2020_X = "X", DH2020_proxies = c("X", "Z", "W"),
                     Oracle_DH2020_U = c("X", "Z", "W", "U"))
    dh_truth <- truth_diaz_hejazi(job$delta, cfg, adjust)
    rows <- estimates$method == method
    estimates$truth[rows] <- unname(dh_truth[estimates$target[rows]])
    estimates$estimand_family[rows] <- paste0("DH_redraw_given_", paste(adjust, collapse = "_"))
    estimates$same_as_proximal_target[rows] <-
      abs(estimates$truth[rows] - unname(truth[estimates$target[rows]])) < 1e-10
  }
  estimates$error <- estimates$estimate - estimates$truth
  estimates$valid <- with(estimates, is.finite(estimate) & is.finite(se) & se >= 0 &
    is.finite(lower) & is.finite(upper) & upper >= lower)
  estimates$covered <- ifelse(estimates$valid,
    estimates$lower <= estimates$truth & estimates$truth <= estimates$upper, NA)
  estimates$ci_length <- ifelse(estimates$valid, estimates$upper - estimates$lower, NA)
  # Replication computation includes DGP generation, every fit, and evaluation;
  # checkpoint I/O is included in invocation_seconds and final wall time.
  elapsed <- proc.time()[["elapsed"]] - start
  estimates$replication_seconds <- elapsed
  value <- list(signature = settings$signature, job = job,
    estimates = .sim_add_job(estimates, job),
    diagnostics = .sim_add_job(diagnostics, job),
    cv_table = .sim_add_job(cv, job),
    conventional_diagnostics = .sim_add_job(conventional_diagnostics, job),
    targeting_diagnostics = .sim_add_job(targeting_diagnostics, job),
    failures = .sim_add_job(failures, job), elapsed_seconds = elapsed)
  .sim_atomic_rds(value, job$checkpoint)
  value$resumed <- FALSE
  value
}

.sim_wilson <- function(success, total, level = 0.95) {
  if (!total) return(c(lower = NA_real_, upper = NA_real_))
  z <- qnorm((1 + level) / 2)
  ph <- success / total
  center <- (ph + z^2 / (2 * total)) / (1 + z^2 / total)
  radius <- z * sqrt(ph * (1 - ph) / total + z^2 / (4 * total^2)) /
    (1 + z^2 / total)
  c(lower = center - radius, upper = center + radius)
}

summarize_simulations <- function(raw) {
  key <- interaction(raw$scenario, raw$n, raw$delta, raw$method, raw$target,
                     drop = TRUE, lex.order = TRUE)
  rows <- lapply(split(raw, key), function(z) {
    good <- z[z$valid, , drop = FALSE]
    requested <- nrow(z)
    successful <- nrow(good)
    covered <- sum(good$covered)
    coverage <- if (successful) covered / successful else NA_real_
    esd <- if (successful >= 2) sd(good$estimate) else NA_real_
    mean_se <- if (successful) mean(good$se) else NA_real_
    wilson <- .sim_wilson(covered, successful)
    data.frame(scenario = z$scenario[1L], n = z$n[1L], delta = z$delta[1L],
      method = z$method[1L], target = z$target[1L], truth = z$truth[1L],
      estimand_family = if ("estimand_family" %in% names(z)) z$estimand_family[1L] else "unspecified",
      same_as_proximal_target = if ("same_as_proximal_target" %in% names(z))
        z$same_as_proximal_target[1L] else NA,
      replications = requested, successful_replications = successful,
      failed_replications = requested - successful,
      failure_rate = (requested - successful) / requested,
      bias = if (successful) mean(good$error) else NA_real_,
      bias_mcse = if (successful >= 2) esd / sqrt(successful) else NA_real_,
      rmse = if (successful) sqrt(mean(good$error^2)) else NA_real_,
      empirical_sd = esd, mean_se = mean_se,
      mean_se_over_empirical_sd = if (is.finite(esd) && esd > 0) mean_se / esd else NA_real_,
      coverage = coverage,
      coverage_mcse = if (successful) sqrt(coverage * (1 - coverage) / successful) else NA_real_,
      coverage_mc_lower = wilson["lower"], coverage_mc_upper = wilson["upper"],
      coverage_failures_as_misses = covered / requested,
      mean_ci_length = if (successful) mean(good$ci_length) else NA_real_,
      rejection_zero = if (successful) mean(good$lower > 0 | good$upper < 0) else NA_real_,
      median_replication_seconds = median(z$replication_seconds),
      p90_replication_seconds = unname(quantile(z$replication_seconds, 0.9)),
      stringsAsFactors = FALSE, row.names = NULL)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(out$scenario, out$n, out$delta, out$target, out$method), , drop = FALSE]
}

run_simulation_grid <- function(ns = c(500L, 1000L, 2000L), replications = 1000L,
                                 scenarios = c("dh_aligned", "nonlinear"),
                                 deltas = 0.5, workers = 1L, seed = 304001L,
                                 control = simulation_control(),
                                 out_dir = "results", resume = TRUE,
                                 timestamped = TRUE, resume_dir = NULL,
                                 export_excel = TRUE, progress = TRUE,
                                 keep_checkpoints = FALSE, reps = NULL) {
  # Legacy programmatic alias; public settings and outputs use replications.
  if (!is.null(reps)) {
    if (!missing(replications) && !identical(as.numeric(replications), as.numeric(reps)))
      stop("Specify only replications, or give matching replications and legacy reps.")
    replications <- reps
  }
  started_time <- Sys.time()
  start <- proc.time()[["elapsed"]]
  stopifnot(length(ns) > 0, all(is.finite(ns)), all(ns >= 50),
            all(ns == as.integer(ns)), length(replications) == 1L, replications >= 1,
            replications == as.integer(replications), length(deltas) > 0, all(is.finite(deltas)),
            length(workers) == 1L, workers >= 1, workers == as.integer(workers),
            length(seed) == 1L, is.finite(seed), seed >= 1, seed < 2e9)
  root <- getOption("proximal_simulation.root")
  if (is.null(root) || !file.exists(file.path(root, "load_all.R"))) {
    stop("First source the project's load_all.R file.")
  }
  if (isTRUE(export_excel)) {
    if (!"PDML_minimax_RKHS" %in% control$methods)
      stop("Excel study output requires PDML_minimax_RKHS for the per-sample-size workbooks.")
    if (any(!control$methods %in% c("PDML_minimax_RKHS", "DH2020_X",
                                  "Oracle_known_bridges", "Oracle_DH2020_U")))
      stop("The Excel study output supports only the four specified study methods.")
    ensure_simulation_reporting()
  }
  ns <- unique(as.integer(ns)); deltas <- unique(deltas); scenarios <- unique(scenarios)
  configs <- simulation_scenarios(scenarios)
  specification <- list(schema = "proximal-stochastic-simulation-v4-excel-only",
    sample_sizes = ns, replications = as.integer(replications), scenarios = scenarios, deltas = deltas,
    seed = seed, control = control, configs = configs,
    source_hashes = .sim_source_hashes(root), R_version = R.version.string)
  signature <- .sim_signature(specification)
  # Validate the source before creating any new output. A resume is read-only
  # with respect to the earlier invocation, including relocated checkpoint paths.
  if (!is.null(resume_dir)) {
    if (!isTRUE(resume)) stop("resume_dir requires resume=TRUE.")
    resume_dir <- normalizePath(resume_dir, winslash = "/", mustWork = TRUE)
    previous_file <- file.path(resume_dir, "run_metadata.rds")
    if (!file.exists(previous_file)) stop("resume_dir has no run_metadata.rds.")
    previous <- readRDS(previous_file)
    if (!identical(previous$signature, signature)) {
      stop("Resume directory contains a different configuration or code version. ",
           "Previous results were not changed.")
    }
    if (!dir.exists(file.path(resume_dir, "checkpoints"))) {
      stop("This completed run has no retained checkpoints. Start a new run; ",
           "set keep_checkpoints=TRUE when retained completed checkpoints are needed.")
    }
  }
  if (isTRUE(timestamped)) {
    out_dir <- .sim_new_run_directory(out_dir, started_time)
  } else {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out_dir <- normalizePath(out_dir, winslash = "/", mustWork = TRUE)
  }
  cp_dir <- file.path(out_dir, "checkpoints")
  dir.create(cp_dir, showWarnings = FALSE)
  metadata_file <- file.path(out_dir, "run_metadata.rds")
  if (file.exists(metadata_file)) {
    previous <- readRDS(metadata_file)
    if (!identical(previous$signature, signature)) {
      stop("Output directory contains a different configuration or code version. ",
           "Choose a new out_dir; previous results were not changed.")
    }
    if (!isTRUE(resume)) stop("Output already exists. Choose a new out_dir.")
  } else {
    if (length(list.files(cp_dir))) stop("Unidentified checkpoints exist; choose a new out_dir.")
    .sim_atomic_rds(list(signature = signature, specification = specification,
      created_at = format(started_time, tz = "UTC", usetz = TRUE),
      created_at_local = format(started_time, "%Y-%m-%d %H:%M:%S", tz = "Asia/Shanghai"),
      timezone = "Asia/Shanghai", resumed_from = resume_dir,
      session = sessionInfo()), metadata_file)
  }
  invocation_id <- basename(out_dir)
  cells <- expand.grid(scenario = scenarios, n = ns, delta = deltas,
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  jobs <- list()
  for (i in seq_len(nrow(cells))) for (r in seq_len(replications)) {
    cell <- cells[i, ]
    data_seed <- simulation_seed(seed, "data", cell$scenario, cell$n, r)
    fit_seed <- simulation_seed(seed, "fit", cell$scenario, cell$n, r)
    id <- sprintf("cell_%03d_rep_%06d", i, r)
    jobs[[length(jobs) + 1L]] <- list(id = id, scenario = cell$scenario,
      n = as.integer(cell$n), delta = cell$delta, replicate = as.integer(r),
      data_seed = data_seed, fit_seed = fit_seed,
      checkpoint = file.path(cp_dir, paste0(id, ".rds")))
  }
  settings <- list(signature = signature, configs = configs, control = control,
                   resume_dir = resume_dir)
  workers <- min(as.integer(workers), length(jobs))
  simulation_start <- proc.time()[["elapsed"]]
  message(length(jobs), " replications; ", workers, " CPU worker(s). Output: ", out_dir)
  if (workers == 1L) {
    results <- vector("list", length(jobs))
    for (i in seq_along(jobs)) {
      results[[i]] <- .sim_execute_job(jobs[[i]], settings)
      if (isTRUE(progress)) .sim_progress(results[[i]], jobs[[i]], i, length(jobs))
    }
  } else {
    thread_variables <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
    previous_thread_environment <- Sys.getenv(thread_variables, unset = NA_character_)
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    on.exit({
      absent <- is.na(previous_thread_environment)
      if (any(absent)) Sys.unsetenv(thread_variables[absent])
      if (any(!absent)) do.call(Sys.setenv, as.list(previous_thread_environment[!absent]))
    }, add = TRUE)
    cluster <- tryCatch(parallel::makePSOCKcluster(workers, setup_timeout = 30),
      error = function(e) stop("Local R workers could not connect. Check local socket permissions ",
        "or set workers=1. Details: ", conditionMessage(e), call. = FALSE))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(path) {
      Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
      options(proximal_simulation.root = path)
      source(file.path(path, "load_all.R"))
      TRUE
    }, root)
    results <- .sim_parallel_jobs(cluster, jobs, settings, progress)
  }
  simulation_wall_seconds <- proc.time()[["elapsed"]] - simulation_start
  raw <- .sim_bind(lapply(results, function(x) x$estimates))
  diagnostics <- .sim_bind(lapply(results, function(x) x$diagnostics))
  tuning <- .sim_bind(lapply(results, function(x) x$cv_table))
  conventional_diagnostics <- .sim_bind(lapply(results, function(x) x$conventional_diagnostics))
  targeting_diagnostics <- .sim_bind(lapply(results, function(x) x$targeting_diagnostics))
  failures <- .sim_bind(lapply(results, function(x) x$failures),
    empty = data.frame(method = character(), fold = integer(), error = character(),
      scenario = character(), n = integer(), delta = numeric(), replicate = integer(),
      data_seed = integer(), fit_seed = integer()))
  replication_runtimes <- do.call(rbind, Map(.sim_runtime_row, results, jobs))
  summary <- summarize_simulations(raw)
  policy_diagnostics <- simulation_policy_diagnostics(configs, deltas, control)
  run_runtime <- data.frame(invocation_id = invocation_id,
    started_at = format(started_time, "%Y-%m-%d %H:%M:%S", tz = "Asia/Shanghai"),
    completed_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "Asia/Shanghai"),
    timezone = "Asia/Shanghai", requested_replications = length(jobs),
    new_replications = sum(!replication_runtimes$resumed),
    resumed_replications = sum(replication_runtimes$resumed), workers = workers,
    simulation_wall_seconds = simulation_wall_seconds,
    total_runtime_seconds = proc.time()[["elapsed"]] - start,
    sum_replication_seconds = sum(replication_runtimes$replication_seconds),
    output_directory = out_dir,
    resumed_from = if (is.null(resume_dir)) "" else resume_dir,
    runtime_scope = if (isTRUE(export_excel))
      "Includes simulation, aggregation and initial exports of all workbooks; excludes final timing-stamp persistence."
      else "Includes simulation and aggregation; no Excel export requested.",
    stringsAsFactors = FALSE)
  workbook_file <- NULL
  pdml_workbook_files <- character()
  if (isTRUE(export_excel)) {
    exported <- export_simulation_study(summary, raw, replication_runtimes,
      run_runtime, out_dir, metadata = list(runtime_started = start,
        signature = signature, specification = specification,
        session_info = capture.output(sessionInfo()),
        failures = failures, policy_diagnostics = policy_diagnostics))
    workbook_file <- exported$workbook_file
    pdml_workbook_files <- exported$pdml_workbook_files
    if (is.list(exported) && !is.null(exported$run_runtime)) {
      run_runtime <- exported$run_runtime
    }
  }
  if (!isTRUE(keep_checkpoints)) {
    resolved_cp <- normalizePath(cp_dir, winslash = "/", mustWork = TRUE)
    expected_cp <- paste0(normalizePath(out_dir, winslash = "/", mustWork = TRUE), "/checkpoints")
    if (!identical(resolved_cp, expected_cp)) stop("Unsafe checkpoint cleanup path.")
    if (unlink(resolved_cp, recursive = TRUE, force = TRUE) != 0L)
      warning("Final outputs are saved, but checkpoint cleanup was incomplete: ", resolved_cp)
    # Reproducibility information is embedded in simulation_results.xlsx.
    # Metadata and checkpoints exist on disk only while work is incomplete.
    if (!file.remove(metadata_file)) warning("Could not remove temporary run metadata: ", metadata_file)
  }
  message(sprintf("Final wall runtime: %.3f seconds. Saved results to %s",
    run_runtime$total_runtime_seconds, out_dir))
  invisible(list(summary = summary, raw = raw, diagnostics = diagnostics,
    tuning = tuning, conventional_diagnostics = conventional_diagnostics,
    targeting_diagnostics = targeting_diagnostics,
    policy_diagnostics = policy_diagnostics, replication_runtimes = replication_runtimes,
    run_runtime = run_runtime, workbook_file = workbook_file,
    pdml_workbook_files = pdml_workbook_files,
    failures = failures, signature = signature,
    elapsed_seconds = run_runtime$total_runtime_seconds, out_dir = out_dir))
}

