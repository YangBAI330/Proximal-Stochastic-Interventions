# Native R workbook reporting for reproducible simulation runs.
# Statistical calculations remain in R; Excel contains typed result snapshots.

ensure_simulation_reporting <- function(install = TRUE,
                                        repos = "https://cloud.r-project.org") {
  if (requireNamespace("openxlsx", quietly = TRUE)) return(invisible(TRUE))
  if (!isTRUE(install)) {
    stop("Excel export requires openxlsx. Run install.packages('openxlsx') before the study.",
         call. = FALSE)
  }
  user_library <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep,
                           fixed = TRUE)[[1L]]
  user_library <- path.expand(user_library[nzchar(user_library)])
  if (!length(user_library)) {
    stop("No standard R user library is configured. Set R_LIBS_USER and install openxlsx.",
         call. = FALSE)
  }
  user_library <- user_library[1L]
  if (!dir.exists(user_library)) dir.create(user_library, recursive = TRUE)
  if (!dir.exists(user_library) || file.access(user_library, 2L) != 0L) {
    stop("The standard R user library is not writable. Install openxlsx in a writable R library.",
         call. = FALSE)
  }
  .libPaths(unique(c(user_library, .libPaths())))
  message("Installing openxlsx in the standard R user library for Excel reporting.")
  utils::install.packages("openxlsx", lib = user_library, repos = repos)
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("openxlsx installation failed. No simulation has started; install the package and retry.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.report_numeric_style <- function(column) {
  if (grepl("seconds$", column)) return("0.000")
  if (column %in% c("coverage", "coverage_mcse", "coverage_mc_lower", "coverage_mc_upper",
                    "coverage_failures_as_misses", "failure_rate", "rejection_zero")) return("0.0%")
  if (column %in% c("n", "replication", "replications", "replicate", "data_seed", "fit_seed", "workers", "failed_methods") ||
      grepl("^n_|_replications$", column)) return("#,##0")
  "0.000000"
}

.report_write_table <- function(wb, sheet, x, title, note, first_row = 6L) {
  stopifnot(is.data.frame(x), ncol(x) >= 1L)
  if (nrow(x) + first_row > 1048576L)
    stop("Excel row limit exceeded for ", sheet, "; reduce the study grid or split it into runs.")
  openxlsx::addWorksheet(wb, sheet, gridLines = FALSE,
    tabColour = if (sheet == "Summary") "#264A72" else NULL)
  title_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 14,
                                      textDecoration = "bold", fontColour = "#20344A")
  header_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 10,
    fgFill = "#264A72", fontColour = "#FFFFFF", textDecoration = "bold",
    halign = "center", valign = "center", wrapText = TRUE)
  openxlsx::writeData(wb, sheet, title, startRow = 2L, colNames = FALSE)
  openxlsx::addStyle(wb, sheet, title_style, rows = 2L, cols = 1L)
  openxlsx::writeData(wb, sheet, note, startRow = 3L, colNames = FALSE)
  if (nrow(x)) {
    openxlsx::writeDataTable(wb, sheet, x, startRow = first_row,
      tableName = gsub(" ", "", paste0(sheet, "Table")), tableStyle = "TableStyleLight9",
      headerStyle = header_style, keepNA = FALSE, withFilter = TRUE)
  } else {
    openxlsx::writeData(wb, sheet, x, startRow = first_row,
                        headerStyle = header_style, keepNA = FALSE)
  }
  widths <- vapply(names(x), function(name) {
    if (name == "method") 34 else if (name %in% c("scenario", "estimand_family", "same_as_proximal_target")) 30 else
      if (name == "md5") 42 else
      if (name == "moment_basis") 80 else
      if (name %in% c("setting", "file")) 50 else
      if (name %in% c("value", "line") || (name == "error" && is.character(x[[name]]))) 100 else
      if (name %in% c("job_id", "invocation_id", "started_at", "completed_at")) 25 else
      if (name %in% c("target", "n", "delta", "replication", "replicate")) 12 else 21
  }, numeric(1))
  openxlsx::setColWidths(wb, sheet, seq_along(widths), widths)
  openxlsx::setRowHeights(wb, sheet, first_row, 34)
  openxlsx::freezePane(wb, sheet, firstActiveRow = first_row + 1L,
                       firstActiveCol = min(4L, ncol(x) + 1L))
  if (nrow(x)) {
    for (j in seq_along(x)) if (is.numeric(x[[j]])) {
      style <- openxlsx::createStyle(numFmt = .report_numeric_style(names(x)[j]),
                                     halign = "right", valign = "center")
      openxlsx::addStyle(wb, sheet, style, rows = first_row + seq_len(nrow(x)),
                         cols = j, gridExpand = TRUE, stack = TRUE)
      # Preserve nonfinite diagnostics as visible text, never silently as zero.
      for (i in which(is.infinite(x[[j]]))) {
        openxlsx::writeData(wb, sheet, as.character(x[[j]][i]),
                            startRow = first_row + i, startCol = j, colNames = FALSE)
      }
    }
  }
  invisible(first_row)
}

.report_write_run_info <- function(wb, run_runtime) {
  sheet <- "Run info"
  if (!sheet %in% names(wb)) openxlsx::addWorksheet(wb, sheet, gridLines = FALSE)
  openxlsx::writeData(wb, sheet, "Run timing and provenance", startRow = 2L, colNames = FALSE)
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(fontName = "Arial", fontSize = 14,
    textDecoration = "bold", fontColour = "#20344A"), rows = 2L, cols = 1L)
  labels <- names(run_runtime)
  notes <- setNames(rep("", length(labels)), labels)
  notes[intersect("total_runtime_seconds", labels)] <- "Final wall-clock runtime; see runtime_scope."
  notes[intersect("simulation_wall_seconds", labels)] <- "Wall time for scheduled replications."
  notes[intersect("sum_replication_seconds", labels)] <-
    "Sum of individual durations; parallel work overlaps, so this is not elapsed wall time."
  missing_values <- vapply(run_runtime, function(value) length(value) == 1L && is.na(value), logical(1))
  notes[missing_values] <- "Not recorded in the historical run."
  openxlsx::writeData(wb, sheet, cbind(Field = labels, Definition = unname(notes)),
                      startRow = 5L, colNames = FALSE)
  # Column B is written one typed cell at a time: numeric runtimes stay numeric.
  openxlsx::writeData(wb, sheet, matrix(c("Field", "Value", "Definition"), 1L),
                      startRow = 4L, colNames = FALSE)
  for (i in seq_along(labels)) {
    value <- run_runtime[[i]][1L]
    openxlsx::writeData(wb, sheet, value, startRow = i + 4L, startCol = 2L,
                        colNames = FALSE, keepNA = FALSE)
    openxlsx::writeData(wb, sheet, unname(notes[i]), startRow = i + 4L, startCol = 3L,
                        colNames = FALSE)
    if (is.numeric(value)) openxlsx::addStyle(wb, sheet,
      openxlsx::createStyle(numFmt = .report_numeric_style(labels[i]), halign = "right"),
      rows = i + 4L, cols = 2L, stack = TRUE)
  }
  openxlsx::setColWidths(wb, sheet, 1:3, c(34, 76, 82))
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(wrapText = TRUE, valign = "center"),
    rows = 5:(length(labels) + 4L), cols = 2:3, gridExpand = TRUE, stack = TRUE)
  openxlsx::setRowHeights(wb, sheet, 5:(length(labels) + 4L), 30)
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(fgFill = "#264A72",
    fontColour = "#FFFFFF", textDecoration = "bold", halign = "center"),
    rows = 4L, cols = 1:3, gridExpand = TRUE)
}

.report_names <- function(x) {
  # Accept historical internal names, but never use n for replication counts.
  renamed <- c(n_requested = "replications", n_success = "successful_replications",
    n_failed = "failed_replications", replicate = "replication")
  for (old in intersect(names(renamed), names(x))) {
    replacement <- unname(renamed[old])
    if (replacement %in% names(x)) stop("Ambiguous reporting columns: ", old, "/", replacement)
    names(x)[names(x) == old] <- replacement
  }
  x
}

.report_columns <- function(x, first) {
  first <- intersect(first, names(x))
  x[c(first, setdiff(names(x), first))]
}

.report_effect_estimates <- function(raw) {
  raw <- .report_names(raw)
  required <- c("scenario", "n", "replication", "delta", "method", "target",
                "estimate", "truth", "valid")
  if (!all(required %in% names(raw)))
    stop("Effect estimates require replication identifiers, estimates, truths, and validity.")
  effects <- c("PIE", "PIIE", "PIDE")
  methods <- c("PDML_minimax_RKHS", "Oracle_known_bridges", "DH2020_X", "Oracle_DH2020_U")
  z <- raw[raw$target %in% effects, , drop = FALSE]
  if (!nrow(z)) stop("No replication-level PIE/PIIE/PIDE estimates to retain for plotting.")
  if (any(!z$method %in% methods)) stop("Unexpected method in effect estimates.")
  keys <- c("scenario", "n", "replication", "delta", "method", "target")
  if (anyDuplicated(z[keys])) stop("Duplicate estimator-effect-replication records.")
  # Keep genuine replication errors. Summaries cannot recover a boxplot's
  # distribution and must never be used to simulate substitute observations.
  z$error <- z$estimate - z$truth
  scenarios <- unique(c("dh_aligned", "nonlinear", "baseline", z$scenario))
  z <- z[order(match(z$scenario, scenarios), z$n, z$delta, z$replication,
               match(z$method, methods), match(z$target, effects)), , drop = FALSE]
  columns <- c(keys, "estimate", "truth", "error", "valid", "data_seed", "fit_seed")
  z <- z[intersect(columns, names(z))]
  rownames(z) <- NULL
  z
}

.report_write_effect_estimates <- function(wb, raw) {
  .report_write_table(wb, "Effect estimates", .report_effect_estimates(raw),
    "Replication-level effect estimates for all methods",
    paste("Plotting data: estimation error = estimate minus the method-specific true effect.",
          "Every replication is retained; failed estimates remain marked invalid."),
    first_row = 6L)
}

.report_new_workbook <- function() {
  wb <- openxlsx::createWorkbook(creator = "Proximal stochastic-intervention study")
  openxlsx::modifyBaseFont(wb, fontName = "Arial", fontSize = 10, fontColour = "#172A3A")
  wb
}

.report_timing <- function(wb, sheet, run_runtime) {
  .report_write_run_info(wb, run_runtime)
  openxlsx::writeData(wb, sheet, "Final runtime (seconds)", startRow = 4L, colNames = FALSE)
  openxlsx::writeData(wb, sheet, run_runtime$total_runtime_seconds,
    startRow = 4L, startCol = 2L, colNames = FALSE, keepNA = FALSE)
  openxlsx::writeData(wb, sheet, if (is.na(run_runtime$total_runtime_seconds))
    "Not recorded" else "", startRow = 4L, startCol = 3L, colNames = FALSE)
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = "0.000", textDecoration = "bold"),
    rows = 4L, cols = 2L)
}

.report_flatten_settings <- function(value, prefix = "") {
  if (is.list(value)) {
    labels <- names(value)
    if (is.null(labels)) labels <- as.character(seq_along(value))
    rows <- lapply(seq_along(value), function(i) {
      path <- paste(c(if (nzchar(prefix)) prefix, labels[i]), collapse = ".")
      .report_flatten_settings(value[[i]], path)
    })
    if (!length(rows)) return(data.frame(setting = character(), value = character()))
    return(do.call(rbind, rows))
  }
  prefix <- sub("(^|\\.)reps$", "\\1replications", prefix)
  prefix <- sub("(^|\\.)ns$", "\\1sample_sizes", prefix)
  data.frame(setting = prefix,
    value = if (is.null(value)) "NULL" else paste(as.character(value), collapse = ", "),
    stringsAsFactors = FALSE)
}

.report_metadata <- function(wb, metadata) {
  specification <- metadata$specification
  if (!is.null(specification)) {
    hashes <- specification$source_hashes
    specification$source_hashes <- NULL
    if (!is.null(metadata$signature)) specification$run_signature <- metadata$signature
    .report_write_table(wb, "Settings", .report_flatten_settings(specification),
      "Study settings", "The configuration used for this run; n denotes sample size.")
    if (length(hashes)) .report_write_table(wb, "Source hashes",
      data.frame(file = names(hashes), md5 = unname(hashes)),
      "Source-code fingerprints", "MD5 hashes identify the exact R source files used for this run.")
  }
  if (!is.null(metadata$session_info)) .report_write_table(wb, "R session",
    data.frame(line = as.character(metadata$session_info)),
    "R session information", "Software and platform information captured for this run.")
  if (!is.null(metadata$policy_diagnostics)) .report_write_table(wb, "Policy diagnostics",
    metadata$policy_diagnostics, "Population policy moment diagnostics",
    "Design diagnostics; not used to tune the estimators. FALSE denotes a failed moment condition.")
  if (!is.null(metadata$failures)) .report_write_table(wb, "Failures",
    .report_names(metadata$failures), "Failed method fits",
    "Failures count toward replications; coverage_failures_as_misses treats them as noncoverage.")
}

export_simulation_study <- function(summary, raw, replication_runtimes, run_runtime,
                                    out_dir, metadata = NULL,
                                    summary_filename = "simulation_results.xlsx") {
  ensure_simulation_reporting()
  if (!is.data.frame(run_runtime) || nrow(run_runtime) != 1L ||
      !"total_runtime_seconds" %in% names(run_runtime))
    stop("run_runtime must contain one row and total_runtime_seconds.")
  if (!is.data.frame(replication_runtimes) ||
      !all(c("scenario", "n", "delta", "replication_seconds") %in% names(replication_runtimes)))
    stop("replication_runtimes must contain one row per replication and replication_seconds.")
  if (!all(c("method", "target", "scenario", "n", "delta") %in% names(summary)) ||
      !all(c("method", "target", "scenario", "n", "delta") %in% names(raw)))
    stop("Summary and replication estimates lack study identifiers.")
  if (!identical(basename(summary_filename), summary_filename) ||
      !grepl("\\.xlsx$", summary_filename, ignore.case = TRUE))
    stop("summary_filename must be an Excel filename, without a directory.")
  if (!is.null(metadata$runtime_started) &&
      (length(metadata$runtime_started) != 1L || !is.finite(metadata$runtime_started)))
    stop("metadata$runtime_started must be a finite elapsed-clock origin.")
  methods <- c("PDML_minimax_RKHS", "Oracle_known_bridges", "DH2020_X", "Oracle_DH2020_U")
  if (any(!summary$method %in% methods) || any(!raw$method %in% methods))
    stop("The compact study export accepts only the four specified study methods.")
  summary <- .report_names(summary)
  raw <- .report_names(raw)
  replication_runtimes <- .report_names(replication_runtimes)
  if (!"replication" %in% names(replication_runtimes) || !"replication" %in% names(raw))
    stop("Replication estimates and runtimes must identify each replication.")
  key_columns <- c("scenario", "n", "delta", "replication")
  if (anyDuplicated(replication_runtimes[key_columns]))
    stop("Replication runtimes must contain exactly one row per replication dataset.")
  targets <- c("PIIE", "PIDE", "PIE")
  summary <- summary[summary$target %in% targets, , drop = FALSE]
  if (!nrow(summary)) stop("No PIE/PIIE/PIDE summaries to export.")
  scenario_order <- unique(c("dh_aligned", "nonlinear", "baseline", summary$scenario))
  summary <- summary[order(match(summary$scenario, scenario_order), summary$n,
    summary$delta, match(summary$method, methods), match(summary$target, targets)), , drop = FALSE]
  if (!"mean_estimate" %in% names(summary) && all(c("truth", "bias") %in% names(summary)))
    summary$mean_estimate <- summary$truth + summary$bias
  summary <- .report_columns(summary, c("scenario", "n", "replications", "method", "target",
    "truth", "mean_estimate", "bias", "rmse", "empirical_sd", "mean_se", "coverage",
    "successful_replications", "failed_replications", "coverage_mcse", "coverage_mc_lower",
    "coverage_mc_upper", "delta"))
  replication_runtimes <- replication_runtimes[order(match(replication_runtimes$scenario,
    scenario_order), replication_runtimes$n, replication_runtimes$delta,
    replication_runtimes$replication), , drop = FALSE]
  replication_runtimes <- .report_columns(replication_runtimes,
    c("scenario", "n", "replication", "replication_seconds", "invocation_seconds", "resumed",
      "failed_methods", "delta", "job_id", "data_seed", "fit_seed"))
  pdml <- raw[raw$method == "PDML_minimax_RKHS", , drop = FALSE]
  if (!nrow(pdml)) stop("No PDML replication estimates to export.")
  sample_sizes <- sort(unique(pdml$n))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- normalizePath(out_dir, winslash = "/", mustWork = TRUE)
  paths <- file.path(out_dir, c(summary_filename, paste0("PDML_replications_n", sample_sizes, ".xlsx")))
  staged <- vapply(paths, function(path) tempfile(".workbook-", tmpdir = out_dir,
    fileext = ".xlsx"), character(1))
  on.exit(unlink(staged), add = TRUE)
  books <- vector("list", length(paths))
  wb <- .report_new_workbook()
  .report_write_table(wb, "Summary", summary, "Final stochastic-intervention summaries",
    "All sample sizes and scenarios; n is sample size, replications is the Monte Carlo count.", first_row = 7L)
  openxlsx::writeData(wb, "Summary",
    "Coverage is among successful replications; coverage_failures_as_misses includes failed fits as misses.",
    startRow = 5L, colNames = FALSE)
  .report_write_effect_estimates(wb, raw)
  .report_write_table(wb, "Replication runtimes", replication_runtimes,
    "Runtime of every replication",
    c("Seconds per dataset, covering generation and all selected estimators; parallel durations overlap.",
      "Original replication time and current invocation time differ when resuming."))
  .report_write_run_info(wb, run_runtime)
  .report_metadata(wb, metadata)
  books[[1L]] <- wb
  for (i in seq_along(sample_sizes)) {
    n <- sample_sizes[i]
    z <- pdml[pdml$n == n, , drop = FALSE]
    z <- z[order(match(z$scenario, scenario_order), z$delta, z$replication,
      match(z$target, c(targets, "psi", "theta", "mu"))), , drop = FALSE]
    z <- .report_columns(z, c("scenario", "n", "replication", "target", "estimate", "truth",
      "error", "se", "lower", "upper", "covered", "valid", "replication_seconds",
      "delta", "method", "data_seed", "fit_seed"))
    wb <- .report_new_workbook()
    .report_write_table(wb, "PDML estimates", z,
      paste0("PDML minimax RKHS: each replication at n = ", n),
      paste("One row per target and replication, for every included scenario. Failed estimates remain present.",
        "Replication runtime covers generation and all selected estimators, not PDML alone."), first_row = 7L)
    .report_write_table(wb, "Replication runtimes", replication_runtimes[
      replication_runtimes$n == n, , drop = FALSE], "Runtime of every replication",
      "One timing row per dataset. Final runtime is for the complete study across all sample sizes.")
    .report_write_run_info(wb, run_runtime)
    books[[i + 1L]] <- wb
  }
  if (!"runtime_scope" %in% names(run_runtime))
    run_runtime$runtime_scope <- "Recorded run wall time; retrospective workbook export excluded."
  for (i in seq_along(books)) {
    .report_timing(books[[i]], if (i == 1L) "Summary" else "PDML estimates", run_runtime)
    openxlsx::saveWorkbook(books[[i]], staged[i], overwrite = TRUE)
  }
  if (!is.null(metadata$runtime_started)) {
    run_runtime$total_runtime_seconds <- proc.time()[["elapsed"]] - metadata$runtime_started
    run_runtime$completed_at <- format(Sys.time(), tz = "Asia/Shanghai", format = "%Y-%m-%d %H:%M:%S")
    run_runtime$runtime_scope <- paste("Includes simulation, aggregation and initial Excel exports of every workbook;",
      "excludes final timing-stamp persistence and checkpoint cleanup.")
    for (i in seq_along(books)) {
      .report_timing(books[[i]], if (i == 1L) "Summary" else "PDML estimates", run_runtime)
      openxlsx::saveWorkbook(books[[i]], staged[i], overwrite = TRUE)
    }
  }
  for (i in seq_along(paths)) {
    if (file.exists(paths[i]) && !file.remove(paths[i]))
      stop("Cannot replace the workbook; close it in Excel: ", paths[i])
    if (!file.rename(staged[i], paths[i])) stop("Cannot commit workbook: ", paths[i])
  }
  invisible(list(path = paths[1L], workbook_file = paths[1L],
    pdml_workbook_files = paths[-1L], paths = paths, run_runtime = run_runtime))
}

# Compatibility wrapper for callers using a named summary-workbook path.
export_simulation_workbook <- function(summary, raw, replication_runtimes, run_runtime,
                                        path, metadata = NULL) {
  export_simulation_study(summary, raw, replication_runtimes, run_runtime,
    dirname(path), metadata, summary_filename = basename(path))
}

export_simulation_excel <- export_simulation_workbook
