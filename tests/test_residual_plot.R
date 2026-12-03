run_residual_plot_tests <- function(project_dir) {
  old_options <- options(proximal_residual_plot.configure_only = TRUE)
  on.exit(options(old_options), add = TRUE)
  source(file.path(project_dir, "plot_residual_boxplots.R"), local = environment())
  ensure_residual_plot_packages()
  methods <- c("PDML_minimax_RKHS", "Oracle_known_bridges", "DH2020_X", "Oracle_DH2020_U")
  raw <- expand.grid(scenario = c("dh_aligned", "nonlinear"), n = c(500, 1000, 2000),
    replication = seq_len(12), method = methods, target = c("PIE", "PIIE", "PIDE"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  raw$delta <- .5
  # Distinct truths detect incorrectly pooling the DH and proximal estimands.
  raw$truth <- match(raw$target, c("PIE", "PIIE", "PIDE")) / 10 +
    .03 * (raw$method == "DH2020_X" & raw$scenario == "nonlinear")
  raw$estimate <- raw$truth + sin(seq_len(nrow(raw))) / sqrt(raw$n)
  raw$valid <- TRUE
  raw$estimate[1] <- NA_real_
  raw$valid[1] <- FALSE
  raw$estimate[2] <- raw$truth[2] + 100
  raw$error <- raw$estimate - raw$truth
  prepared <- prepare_residual_plot_data(raw)
  stopifnot(nrow(prepared$counts) == 72L, nrow(prepared$data) == 863L,
    prepared$excluded == 1L, max(prepared$data$residual) == 100,
    all(prepared$data$residual == prepared$data$estimate - prepared$data$truth),
    sum(prepared$counts$excluded_replications) == 1L,
    identical(levels(prepared$data$Method), c("PDML", "Oracle PDML", "DH", "Oracle DH")))
  single <- prepare_residual_plot_data(raw, "nonlinear", 1000)
  stopifnot(nrow(single$data) == 144L, all(single$data$scenario == "nonlinear"),
    all(single$data$n == 1000), nrow(single$counts) == 12L)
  expect_error <- function(expr, pattern) {
    problem <- tryCatch({ force(expr); NULL }, error = conditionMessage)
    stopifnot(!is.null(problem), grepl(pattern, problem, fixed = TRUE))
  }
  expect_error(prepare_residual_plot_data(rbind(raw, raw[2, ])), "Duplicate")
  expect_error(prepare_residual_plot_data(raw[-2, ]), "Missing or inconsistent replication IDs")
  bad_error <- raw
  bad_error$error[2] <- 0
  expect_error(prepare_residual_plot_data(bad_error), "Stored error disagrees")
  multiple_policy <- rbind(raw, transform(raw, delta = 1))
  expect_error(prepare_residual_plot_data(multiple_policy), "multiple or invalid policy deltas")
  stopifnot(nrow(prepare_residual_plot_data(multiple_policy, delta = .5)$data) == 863L)
  expect_error(residual_plot_selection("baseline", 500), "DGP_TO_PLOT")
  expect_error(residual_plot_selection("linear", 4000), "SAMPLE_SIZE_TO_PLOT")
  expect_error(residual_plot_run("../outside", project_dir), "just the folder name")
  for (limits in list(1, c(1, 1), c(1, -1), c(-Inf, 1), c(NA_real_, 1), "all"))
    expect_error(residual_plot_limits(limits), "PLOT_Y_LIMITS")
  stopifnot(is.null(residual_plot_limits(NULL)),
    identical(residual_plot_limits(c(-.1, .25)), c(-.1, .25)))
  # Verify the workbook header offset, selected run, rendered facets and export
  # using a disposable fixture. No simulation results are generated or changed.
  fixture_root <- tempfile("residual-plot-test-")
  dir.create(fixture_root)
  on.exit(unlink(fixture_root, recursive = TRUE), add = TRUE)
  run_names <- c("2026-01-01_00-00-00", "2026-01-02_00-00-00")
  for (run_name in run_names) {
    run_path <- file.path(fixture_root, "results", run_name)
    dir.create(run_path, recursive = TRUE)
    workbook <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(workbook, "Effect estimates")
    openxlsx::writeData(workbook, "Effect estimates", "Replication effect estimates", startRow = 1L)
    openxlsx::writeData(workbook, "Effect estimates", raw, startRow = 6L)
    openxlsx::saveWorkbook(workbook, file.path(run_path, "simulation_results.xlsx"))
  }
  stopifnot(basename(residual_plot_run("latest", fixture_root)) == run_names[2],
    basename(residual_plot_run(run_names[1], fixture_root)) == run_names[1])
  from_excel <- read_residual_plot_data(residual_plot_run(run_names[1], fixture_root))
  reread <- prepare_residual_plot_data(from_excel)
  stopifnot(nrow(reread$data) == 863L, reread$excluded == 1L,
    max(abs(sort(reread$data$residual) - sort(prepared$data$residual))) < 1e-12)
  rendered <- run_residual_boxplots("both", "all", run_names[1], root = fixture_root, display = FALSE)
  built <- ggplot2::ggplot_build(rendered$plot)
  stopifnot(all(file.exists(rendered$paths)), all(file.info(rendered$paths)$size > 1000),
    nrow(built$layout$layout) == 6L, nrow(built$data[[2]]) == 72L,
    any(vapply(built$data[[2]]$outliers, function(x) 100 %in% x, logical(1))),
    identical(sort(list.files(file.path(fixture_root, "results", run_names[1]))),
      "simulation_results.xlsx"))
  zoomed <- run_residual_boxplots("both", "all", run_names[1], root = fixture_root,
    y_limits = c(-.1, .25), display = FALSE)
  zoom_built <- ggplot2::ggplot_build(zoomed$plot)
  statistics <- c("ymin", "lower", "middle", "upper", "ymax", "outliers")
  stopifnot(identical(rendered$data, zoomed$data),
    identical(built$data[[2]][statistics], zoom_built$data[[2]][statistics]),
    identical(zoomed$plot$coordinates$limits$y, c(-.1, .25)),
    all(vapply(zoom_built$layout$panel_params,
      function(panel) identical(panel$y.range, c(-.1, .25)), logical(1))),
    all(grepl("_zoom\\.(png|pdf)$", zoomed$paths)),
    all(file.exists(c(rendered$paths, zoomed$paths))),
    grepl("1 estimate is outside the displayed range", zoomed$plot$labels$caption, fixed = TRUE))
  # Missing raw data produces a clear error rather than synthetic boxplots.
  missing_path <- file.path(fixture_root, "results", "2026-01-03_00-00-00")
  dir.create(missing_path)
  openxlsx::write.xlsx(list(Summary = data.frame(bias = 0)),
    file.path(missing_path, "simulation_results.xlsx"))
  expect_error(read_residual_plot_data(missing_path), "cannot reconstruct boxplots")
  cat("Residual-plot filtering, method-specific truth, accounting, workbook, rendering and zoom tests passed.\n")
}
