#!/usr/bin/env Rscript
# Edit these THREE commands, then source this entire script in R/RStudio.
# "linear" selects the primary (dh_aligned) DGP; "both" draws both DGPs.
DGP_TO_PLOT <- "both"                    # "linear", "nonlinear", or "both"
SAMPLE_SIZE_TO_PLOT <- "all"              # 500, 1000, 2000, or "all"
RESULTS_SUBFOLDER <- "latest"             # folder inside results/; or "latest"

# Optional display zoom; NULL shows the full range. Values outside this window
# remain in the boxplot calculations. Example: PLOT_Y_LIMITS <- c(-0.10, 0.25)
PLOT_Y_LIMITS <- NULL

# Examples:
# DGP_TO_PLOT <- "nonlinear"
# SAMPLE_SIZE_TO_PLOT <- 1000
# RESULTS_SUBFOLDER <- "2026-11-09_21-03-30"
# SAMPLE_SIZE_TO_PLOT <- c(500, 2000)      # also allows a subset of sample sizes

# Optional: select a policy delta if a run contains more than one; NULL uses
# the only delta present in the selected data. Figures are saved outside results/.
DELTA_TO_PLOT <- NULL
PLOT_OUTPUT_DIRECTORY <- "output/plots"

# A residual here is a replication's effect estimate minus that method's own
# structural causal truth. It is NOT an outcome-model residual Y - fitted(Y).
# The primary DGP is labeled "Linear DGP" to match the requested comparison;
# its outcome already contains quadratic A and U terms, as stated in the caption.
# The script reads real replication estimates; it never simulates a boxplot
# from bias/SD summaries or refits an estimator.

if (.Platform$OS.type == "windows" &&
    any(Sys.getenv(c("LC_ALL", "LC_CTYPE", "LANG")) == "C.UTF-8") &&
    !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE))
}

residual_plot_root <- function() {
  filename <- "plot_residual_boxplots.R"
  paths <- vapply(sys.frames(), function(frame) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1L && !is.na(path)) path else ""
  }, character(1))
  paths <- paths[nzchar(paths) & basename(paths) == filename]
  if (length(paths)) return(dirname(normalizePath(tail(paths, 1L), winslash = "/")))
  args <- commandArgs(trailingOnly = FALSE)
  paths <- sub("^--file=", "", args[grepl("^--file=", args)])
  paths <- paths[basename(paths) == filename]
  if (length(paths)) return(dirname(normalizePath(paths[1L], winslash = "/")))
  root <- getOption("proximal_simulation.root", getwd())
  if (!file.exists(file.path(root, filename)))
    stop("Cannot locate the project. Source plot_residual_boxplots.R by its full path.")
  normalizePath(root, winslash = "/", mustWork = TRUE)
}
.residual_plot_project_directory <- residual_plot_root()

ensure_residual_plot_packages <- function() {
  required <- c("ggplot2", "openxlsx")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    library_path <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep,
                            fixed = TRUE)[[1L]]
    library_path <- path.expand(library_path[nzchar(library_path)])
    if (!length(library_path))
      stop("Install the plotting packages first: install.packages(c('ggplot2', 'openxlsx')).")
    library_path <- library_path[1L]
    dir.create(library_path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(library_path) || file.access(library_path, 2L) != 0L)
      stop("The R user library is not writable. Install ggplot2 and openxlsx in a writable library.")
    .libPaths(unique(c(library_path, .libPaths())))
    message("Installing plotting package(s): ", paste(missing, collapse = ", "))
    utils::install.packages(missing, lib = library_path, repos = "https://cloud.r-project.org")
    if (any(!vapply(required, requireNamespace, logical(1), quietly = TRUE)))
      stop("Plotting dependencies are unavailable; install ggplot2 and openxlsx, then retry.")
  }
  invisible(TRUE)
}

residual_plot_selection <- function(dgp, sample_sizes) {
  if (!is.character(dgp) || length(dgp) != 1L || is.na(dgp) ||
      !tolower(dgp) %in% c("linear", "nonlinear", "both"))
    stop("DGP_TO_PLOT must be 'linear', 'nonlinear', or 'both'.")
  dgp <- tolower(dgp)
  scenarios <- switch(dgp, linear = "dh_aligned", nonlinear = "nonlinear",
                      both = c("dh_aligned", "nonlinear"))
  if (identical(sample_sizes, "all")) {
    sample_sizes <- c(500L, 1000L, 2000L)
  } else {
    if (!is.numeric(sample_sizes) || !length(sample_sizes) || anyNA(sample_sizes) ||
        any(!is.finite(sample_sizes)) || any(!sample_sizes %in% c(500, 1000, 2000)))
      stop("SAMPLE_SIZE_TO_PLOT must be 500, 1000, 2000, 'all', or a numeric subset of these sizes.")
    sample_sizes <- sort(unique(as.integer(sample_sizes)))
  }
  list(dgp = dgp, scenarios = scenarios, sample_sizes = sample_sizes)
}

residual_plot_run <- function(results_subfolder, root) {
  if (!is.character(results_subfolder) || length(results_subfolder) != 1L ||
      is.na(results_subfolder) || !nzchar(results_subfolder))
    stop("RESULTS_SUBFOLDER must name a folder inside results/, or be 'latest'.")
  parent <- file.path(root, "results")
  if (identical(tolower(results_subfolder), "latest")) {
    candidates <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
    candidates <- candidates[file.exists(file.path(candidates, "simulation_results.xlsx"))]
    candidates <- candidates[grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}_[0-9]{2}-[0-9]{2}-[0-9]{2}",
                                  basename(candidates))]
    if (!length(candidates)) stop("No completed timestamped simulation_results.xlsx found under results/.")
    run <- candidates[order(basename(candidates), decreasing = TRUE)][1L]
  } else {
    if (grepl("[/\\\\]", results_subfolder) || results_subfolder %in% c(".", ".."))
      stop("RESULTS_SUBFOLDER is just the folder name inside results/, not a full path.")
    run <- file.path(parent, results_subfolder)
  }
  path <- file.path(run, "simulation_results.xlsx")
  if (!file.exists(path)) stop("Summary workbook not found: ", path)
  normalizePath(run, winslash = "/", mustWork = TRUE)
}

read_residual_plot_data <- function(run_directory) {
  path <- file.path(run_directory, "simulation_results.xlsx")
  sheet <- "Effect estimates"
  if (!sheet %in% openxlsx::getSheetNames(path)) {
    stop("This run has no 'Effect estimates' sheet containing all four methods' replication data. ",
      "Bias and standard-deviation summaries cannot reconstruct boxplots. ",
      "Use a run exported with the revised simulation script, or restore the original ",
      "replication estimates into this sheet before plotting.", call. = FALSE)
  }
  if (requireNamespace("readxl", quietly = TRUE)) {
    data <- as.data.frame(readxl::read_excel(path, sheet = sheet, skip = 5L,
      .name_repair = "minimal"), stringsAsFactors = FALSE)
  } else {
    data <- openxlsx::read.xlsx(path, sheet = sheet, startRow = 6L,
                               check.names = FALSE, skipEmptyRows = TRUE)
  }
  data
}

prepare_residual_plot_data <- function(data, dgp = "both", sample_sizes = "all", delta = NULL) {
  selection <- residual_plot_selection(dgp, sample_sizes)
  required <- c("scenario", "n", "replication", "delta", "method", "target",
                "estimate", "truth", "valid")
  absent <- setdiff(required, names(data))
  if (length(absent)) stop("Missing replication-data columns: ", paste(absent, collapse = ", "))
  methods <- c("PDML_minimax_RKHS", "Oracle_known_bridges", "DH2020_X", "Oracle_DH2020_U")
  effects <- c("PIE", "PIIE", "PIDE")
  selected <- data[data$scenario %in% selection$scenarios &
    data$n %in% selection$sample_sizes & data$method %in% methods & data$target %in% effects, , drop = FALSE]
  if (!nrow(selected)) stop("No replication estimates match the selected DGP and sample size.")
  if (!is.null(delta)) {
    if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta))
      stop("DELTA_TO_PLOT must be NULL or one finite numeric value.")
    selected <- selected[is.finite(selected$delta) & abs(selected$delta - delta) < 1e-12, , drop = FALSE]
    if (!nrow(selected)) stop("No estimates match DELTA_TO_PLOT.")
  }
  if (anyNA(selected$delta) || any(!is.finite(selected$delta)) ||
      length(unique(selected$delta)) != 1L)
    stop("The selected data contain multiple or invalid policy deltas; set DELTA_TO_PLOT to one value.")
  if (!is.numeric(selected$replication) || anyNA(selected$replication) ||
      any(!is.finite(selected$replication) | selected$replication < 1 |
          selected$replication != floor(selected$replication)))
    stop("Each replication must have a positive integer replication identifier.")
  keys <- c("scenario", "n", "delta", "method", "target", "replication")
  if (anyDuplicated(selected[keys])) stop("Duplicate replication/effect rows found; refusing to double-count them.")
  if (!is.numeric(selected$estimate) || !is.numeric(selected$truth))
    stop("estimate and truth must be numeric Excel columns.")
  valid_text <- toupper(as.character(selected$valid))
  if (any(!is.na(valid_text) & !valid_text %in% c("TRUE", "FALSE", "1", "0")))
    stop("valid must contain TRUE/FALSE (or 1/0), with missing values treated as invalid.")
  selected$valid <- !is.na(valid_text) & valid_text %in% c("TRUE", "1")
  selected$residual <- selected$estimate - selected$truth
  if ("error" %in% names(selected)) {
    if (!is.numeric(selected$error)) stop("error must be a numeric Excel column.")
    finite <- is.finite(selected$residual) & is.finite(selected$error)
    if (any(abs(selected$error[finite] - selected$residual[finite]) >
            1e-10 * pmax(1, abs(selected$residual[finite]))))
      stop("Stored error disagrees with estimate minus method-specific truth.")
  }
  selected$plot_valid <- selected$valid & is.finite(selected$residual)
  # Require every requested cell and exactly the same replication IDs across
  # methods/effects. A failed fit is retained as an invalid row, never removed
  # from the input grid before this accounting check.
  for (scenario in selection$scenarios) for (n in selection$sample_sizes) {
    cell <- selected[selected$scenario == scenario & selected$n == n, , drop = FALSE]
    expected_ids <- sort(unique(cell$replication))
    if (!length(expected_ids)) stop("Missing selected cell: ", scenario, ", n=", n, ".")
    for (method in methods) for (effect in effects) {
      z <- cell[cell$method == method & cell$target == effect, , drop = FALSE]
      if (!identical(sort(z$replication), expected_ids))
        stop("Missing or inconsistent replication IDs for ", scenario, ", n=", n,
             ", method=", method, ", effect=", effect, ".")
      if (!any(z$plot_valid))
        stop("No finite valid estimates to draw for ", scenario, ", n=", n,
             ", method=", method, ", effect=", effect, ".")
    }
  }
  counts <- aggregate(list(replications = rep(1L, nrow(selected)),
    plotted_replications = as.integer(selected$plot_valid)),
    selected[c("scenario", "n", "method", "target")], sum)
  counts$excluded_replications <- counts$replications - counts$plotted_replications
  plotted <- selected[selected$plot_valid, , drop = FALSE]
  plotted$Method <- factor(plotted$method, levels = methods,
    labels = c("PDML", "Oracle PDML", "DH", "Oracle DH"))
  plotted$DGP <- factor(plotted$scenario, levels = c("dh_aligned", "nonlinear"),
    labels = c("Linear DGP", "Nonlinear DGP"))
  plotted$Effect <- factor(plotted$target, levels = effects)
  plotted$Sample_size <- factor(plotted$n, levels = selection$sample_sizes,
    labels = paste0("n = ", format(selection$sample_sizes, big.mark = ",", trim = TRUE)))
  list(data = plotted, counts = counts, selection = selection,
       delta = unique(selected$delta), excluded = sum(!selected$plot_valid))
}

residual_plot_limits <- function(y_limits) {
  if (is.null(y_limits)) return(NULL)
  if (!is.numeric(y_limits) || length(y_limits) != 2L ||
      anyNA(y_limits) || any(!is.finite(y_limits)) || y_limits[1L] >= y_limits[2L])
    stop("PLOT_Y_LIMITS must be NULL or two finite increasing numbers.")
  as.numeric(y_limits)
}

make_residual_boxplot <- function(prepared, y_limits = NULL) {
  y_limits <- residual_plot_limits(y_limits)
  data <- prepared$data
  colours <- c("500" = "#F8766D", "1000" = "#00BA38", "2000" = "#619CFF")
  fill_values <- colours[as.character(prepared$selection$sample_sizes)]
  names(fill_values) <- levels(data$Sample_size)
  min_reps <- min(prepared$counts$replications)
  max_reps <- max(prepared$counts$replications)
  replication_text <- if (min_reps == max_reps)
    paste(format(min_reps, big.mark = ","), "requested replications per box") else
      paste0(min_reps, "-", max_reps, " requested replications per box")
  view_caption <- if (is.null(y_limits)) {
    "All finite valid estimates and outliers are shown."
  } else {
    outside <- sum(data$residual < y_limits[1L] | data$residual > y_limits[2L])
    paste0("\nDisplay zoom: [", paste(format(y_limits, trim = TRUE), collapse = ", "),
      "]; ", format(outside, big.mark = ",", trim = TRUE),
      if (outside == 1L) " estimate is" else " estimates are", " outside the displayed range.",
      "\nAll finite valid estimates, including off-axis values, remain in the boxplot calculations.")
  }
  caption <- paste0("Residual = estimate - method-specific true effect. ", view_caption,
    if (prepared$excluded) paste0(" Excluded invalid effect estimates: ", prepared$excluded, ".") else "",
    if ("dh_aligned" %in% prepared$selection$scenarios)
      "\n'Linear DGP' denotes the primary polynomial scenario; it includes quadratic A and U terms." else "")
  caption_width <- if (length(prepared$selection$scenarios) == 1L) 100L else 160L
  caption <- paste(vapply(strsplit(caption, "\n", fixed = TRUE)[[1L]], function(line)
    paste(strwrap(line, width = caption_width), collapse = "\n"), character(1)), collapse = "\n")
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = Method, y = residual, fill = Sample_size)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#E31A1C", linetype = "dashed", linewidth = 0.45) +
    ggplot2::geom_boxplot(width = 0.72, position = ggplot2::position_dodge2(width = 0.82, preserve = "single"),
      colour = "#444444", linewidth = 0.35, outlier.size = 0.45, outlier.alpha = 0.4,
      outlier.stroke = 0.1, na.rm = FALSE) +
    ggplot2::facet_grid(Effect ~ DGP, scales = "free_y", drop = TRUE) +
    ggplot2::scale_fill_manual(values = fill_values, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.08))) +
    ggplot2::labs(title = "Residual distributions across simulation replications",
      subtitle = paste0(replication_text, " | policy delta = ", format(prepared$delta)),
      x = "Method", y = "Estimation error", fill = "Sample size", caption = caption) +
    ggplot2::theme_bw(base_size = 11, base_family = "sans") +
    ggplot2::theme(panel.border = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#E6E6E6", linewidth = 0.3),
      strip.background = ggplot2::element_rect(fill = "#F0F3F6", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", size = 12),
      axis.text.x = ggplot2::element_text(colour = "#252525", size = 10),
      axis.title = ggplot2::element_text(size = 11),
      plot.title = ggplot2::element_text(face = "bold", size = 15),
      plot.subtitle = ggplot2::element_text(size = 10, colour = "#444444"),
      plot.caption = ggplot2::element_text(hjust = 0, size = 9, colour = "#444444"),
      legend.position = "bottom", legend.title = ggplot2::element_text(face = "bold"),
      panel.spacing = grid::unit(1.1, "lines"),
      plot.margin = ggplot2::margin(12, 16, 12, 12))
  # Coordinate limits zoom after computing the boxplots; scale limits would
  # instead remove values before calculating the quartiles and whiskers.
  if (!is.null(y_limits))
    plot <- plot + ggplot2::coord_cartesian(ylim = y_limits,
      xlim = c(0.4, nlevels(data$Method) + 0.6), clip = "on", expand = FALSE)
  plot
}

run_residual_boxplots <- function(dgp = DGP_TO_PLOT, sample_sizes = SAMPLE_SIZE_TO_PLOT,
                                  results_subfolder = RESULTS_SUBFOLDER,
                                  delta = DELTA_TO_PLOT,
                                  output_directory = PLOT_OUTPUT_DIRECTORY,
                                  y_limits = PLOT_Y_LIMITS,
                                  root = .residual_plot_project_directory, display = interactive()) {
  residual_plot_selection(dgp, sample_sizes) # reject invalid settings before package installation
  y_limits <- residual_plot_limits(y_limits)
  run_directory <- residual_plot_run(results_subfolder, root)
  ensure_residual_plot_packages()
  prepared <- prepare_residual_plot_data(read_residual_plot_data(run_directory),
                                         dgp, sample_sizes, delta)
  plot <- make_residual_boxplot(prepared, y_limits)
  if (!is.character(output_directory) || length(output_directory) != 1L ||
      is.na(output_directory) || !nzchar(output_directory)) stop("Invalid plot output directory.")
  if (!grepl("^([A-Za-z]:[/\\\\]|[/\\\\])", output_directory))
    output_directory <- file.path(root, output_directory)
  output_directory <- file.path(output_directory, basename(run_directory))
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  output_directory <- normalizePath(output_directory, winslash = "/", mustWork = TRUE)
  stem <- paste0("residual_boxplots_", prepared$selection$dgp, "_n",
    paste(prepared$selection$sample_sizes, collapse = "-"), "_delta",
    gsub("\\.", "p", format(prepared$delta, scientific = FALSE, trim = TRUE)),
    if (!is.null(y_limits)) "_zoom" else "")
  paths <- file.path(output_directory, paste0(stem, c(".png", ".pdf")))
  width <- if (length(prepared$selection$scenarios) == 2L) 12.5 else 8
  ggplot2::ggsave(paths[1L], plot = plot, width = width, height = 9,
    units = "in", dpi = 300, bg = "white")
  ggplot2::ggsave(paths[2L], plot = plot, width = width, height = 9,
    units = "in", device = grDevices::pdf, useDingbats = FALSE, bg = "white")
  if (isTRUE(display)) print(plot)
  message("Read run: ", basename(run_directory))
  message("Residual rows plotted: ", nrow(prepared$data),
          "; invalid effect estimates excluded: ", prepared$excluded)
  if (prepared$excluded) print(prepared$counts[prepared$counts$excluded_replications > 0, ], row.names = FALSE)
  message("Saved PNG: ", paths[1L])
  message("Saved PDF: ", paths[2L])
  invisible(list(plot = plot, data = prepared$data, counts = prepared$counts,
                 paths = paths, run_directory = run_directory))
}

# Tests and programmatic callers can load the functions without drawing:
# options(proximal_residual_plot.configure_only = TRUE)
if (!isTRUE(getOption("proximal_residual_plot.configure_only", FALSE))) {
  residual_plot_result <- run_residual_boxplots()
}
