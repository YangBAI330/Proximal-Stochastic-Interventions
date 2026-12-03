# Store the fitted R estimates as numeric snapshots. All effect statistics in
# the Effects worksheet use arrests per 100 trainees, including SEs and interval limits.
write_jobcorps_workbook <- function(path, effects, cohort, settings,
                                    dose_support = NULL, proxy_diagnostics = NULL,
                                    policy_selections) {
  if (!requireNamespace("openxlsx", quietly = TRUE))
    stop("Install the R package openxlsx to write the Job Corps workbook.")
  increments <- paste(settings$increments_hours, collapse = ", ")
  expected <- expand.grid(min_hours = settings$min_hours, increments_hours = increments,
                          delta_hours = settings$target_hours, move_probability = settings$move_probability,
                          KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  key <- function(data, columns) do.call(paste, c(unname(as.list(data[columns])), sep = "/"))
  policy_keys <- names(expected)
  expected_keys <- key(expected, policy_keys)
  saved_keys <- key(policy_selections, policy_keys)
  if (!nrow(cohort) || anyDuplicated(cohort$specification) ||
      anyDuplicated(expected_keys) || anyDuplicated(saved_keys) || !setequal(saved_keys, expected_keys))
    stop("Expected a cohort record and the complete grid of policy selections.")
  effect_counts <- table(factor(key(effects, policy_keys), levels = expected_keys),
                         factor(effects$effect, levels = c("PIE", "PIIE", "PIDE")))
  if (nrow(effects) != 3L * nrow(policy_selections) || any(effect_counts != 1L))
    stop("Expected all three effects once per policy setting.")
  effect_columns <- c("specification", "population", "delta_hours", "move_probability",
    "min_hours", "increments_hours",
    "effect", "estimate_per_100", "se_per_100", "lower_per_100", "upper_per_100",
    "n", "n_positive", "n_zero", "n_eligible", "mean_added_weeks")
  effects <- effects[, effect_columns, drop = FALSE]
  effects$pointwise_excludes_zero <- effects$lower_per_100 > 0 | effects$upper_per_100 < 0
  if (!is.null(dose_support)) {
    support_columns <- c("specification", setdiff(policy_keys, "move_probability"))
    support_keys <- key(dose_support, support_columns)
    index <- match(key(effects, support_columns), support_keys)
    if (anyNA(index) || anyDuplicated(support_keys)) stop("Inconsistent conditional dose-support counts.")
    effects$n_without_nearby_trainee <- dose_support$n_without_nearby_trainee[index]
  }
  effect_order <- match(effects$effect, c("PIE", "PIIE", "PIDE"))
  if (anyNA(effect_order)) stop("Unexpected effect name.")
  effects <- effects[order(effects$delta_hours, effects$move_probability, effect_order), ]

  if (!identical(as.character(cohort$specification), "discussion_all") ||
      !all(effects$specification == "discussion_all" & effects$population == "positive_dose"))
    stop("Expected discussion_all effects among positive-dose trainees.")
  effects[c("specification", "population")] <- NULL
  proxies <- data.frame(
    treatment_proxy_Z = "Recruiter discussion time",
    outcome_proxy_W = "Arrest history before assignment",
    included_positive = cohort$included_positive, included_zero = cohort$included_zero,
    missing_proxy_items = "Separate missing category for e12.",
    z_columns = cohort$z_columns, w_columns = cohort$w_columns, x_columns = cohort$x_columns,
    proxy_source = "Supplied Job Corps design discussion",
    identification_caveat = "Recruiter advice could affect later work directly. Arrest history could influence recruitment and employment.",
    raw_positive = cohort$raw_positive, raw_zero = cohort$raw_zero,
    stringsAsFactors = FALSE)
  if (!is.null(proxy_diagnostics)) {
    # Correlations involving missingness indicators can primarily describe
    # questionnaire response patterns. Summarize recorded categories here.
    r <- subset(proxy_diagnostics, target == "theta" &
      !grepl("missing|missdum", z) & !grepl("missing|missdum", w))
    proxies$max_abs_partial_corr_theta <- vapply(cohort$specification, function(s) {
      values <- r$partial_correlation[r$specification == s & is.finite(r$partial_correlation)]
      if (length(values)) max(abs(values)) else NA_real_
    }, numeric(1))
  }
  policies <- policy_selections
  policies <- policies[order(policies$delta_hours, policies$move_probability), ]

  wb <- openxlsx::createWorkbook(creator = "Job Corps real data application")
  openxlsx::modifyBaseFont(wb, fontSize = 10, fontName = "Arial", fontColour = "#223548")
  title_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 15,
    textDecoration = "bold", fontColour = "#173A52", border = "bottom",
    borderColour = "#A4B8C3", valign = "center")
  note_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 10,
    fontColour = "#394F60", valign = "center")
  header_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 10,
    fgFill = "#28556D", fontColour = "#FFFFFF", textDecoration = "bold",
    halign = "center", valign = "center", wrapText = TRUE)
  body_style <- openxlsx::createStyle(valign = "center")
  wrap_style <- openxlsx::createStyle(valign = "center", wrapText = TRUE)
  write_sheet <- function(sheet, table_name, data, title, notes, widths, wrap = FALSE) {
    openxlsx::addWorksheet(wb, sheet, gridLines = FALSE,
      tabColour = if (sheet == "Effects") "#28556D" else "#839CA8")
    for (i in seq_along(c(title, notes))) {
      row <- i + 1L
      openxlsx::mergeCells(wb, sheet, cols = 1:8, rows = row)
      openxlsx::writeData(wb, sheet, c(title, notes)[i], startRow = row, colNames = FALSE)
      openxlsx::addStyle(wb, sheet, if (i == 1L) title_style else note_style,
                         rows = row, cols = 1:8, gridExpand = TRUE)
    }
    openxlsx::writeDataTable(wb, sheet, data, startRow = 6L, tableName = table_name,
      tableStyle = "TableStyleLight1", headerStyle = header_style, withFilter = TRUE)
    for (j in seq_along(data)) {
      name <- names(data)[j]
      width <- if (name %in% names(widths)) widths[[name]] else max(15, nchar(name) + 3)
      openxlsx::setColWidths(wb, sheet, cols = j, widths = width)
      body_rows <- 6L + seq_len(nrow(data))
      openxlsx::addStyle(wb, sheet, if (wrap) wrap_style else body_style,
        rows = body_rows, cols = j, gridExpand = TRUE, stack = TRUE)
      if (is.numeric(data[[name]])) {
        format <- if (name == "move_probability") {
          pct <- 100 * data[[name]]
          if (all(abs(pct - round(pct)) < 1e-10)) "0%" else "0.00%"
        } else if (name == "expected_recipients") "#,##0.00" else if (
          name %in% c("delta_hours", "min_hours", "gamma", "bandwidth")) "GENERAL" else if (
          endsWith(name, "_per_100") || startsWith(name, "mean_added_weeks") ||
          name == "max_abs_partial_corr_theta") "0.0000" else "#,##0"
        openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = format),
          rows = body_rows, cols = j, gridExpand = TRUE, stack = TRUE)
      }
    }
    openxlsx::setRowHeights(wb, sheet, 1:6, c(8, 26, 17, 17, 17, 34))
    if (wrap) openxlsx::setRowHeights(wb, sheet, 6L + seq_len(nrow(data)), 96)
    openxlsx::freezePane(wb, sheet, firstActiveRow = 7L, firstActiveCol = if (wrap) 2L else 3L)
  }
  weeks <- paste(settings$increments_hours / 40, collapse = ", ")
  conversion <- sprintf("One extra training week equals 40 classroom hours. The extensions of %s weeks correspond to %s hours, respectively.", weeks, increments)
  write_sheet("Effects", "JobCorpsEffects", effects, "Random additional training hours and year-four arrests", c(
    "Changes in arrests per 100 trainees. PIE is the total effect, PIIE operates through year-two employment, and PIDE holds employment at its natural value.",
    conversion,
    "Each effect has a two-sided 95% Wald interval equal to its estimate plus or minus 1.96 times its cross-fitted standard error."),
    c(delta_hours = 14, move_probability = 21, increments_hours = 29,
      effect = 10, estimate_per_100 = 21, lower_per_100 = 19, upper_per_100 = 19,
      se_per_100 = 16, n = 9, n_zero = 12, n_positive = 14, n_eligible = 14))
  write_sheet("Proxy selections", "JobCorpsProxies", proxies, "Discussion proxies for positive-dose trainees", c(
    "discussion_all uses recruiter discussion time as Z and prior arrest as W. Missing recruiter discussion time is a separate category.",
    "The reported correlations condition on dose, dose squared, baseline covariates and year-two employment. They describe observed proxy-category associations.",
    "The source data are the Huber et al. replication release (doi:10.7910/DVN/AJ7Q9B). Natural training is measured in 40-hour weeks."),
    c(treatment_proxy_Z = 36, outcome_proxy_W = 42, included_positive = 21,
      included_zero = 17, missing_proxy_items = 34, z_columns = 38, w_columns = 40, x_columns = 54,
      identification_caveat = 58, proxy_source = 38), wrap = TRUE)
  write_sheet("Policy selections", "JobCorpsPolicies", policies, "Training offers and allocation chances", c(
    "A trainee is eligible when natural hours a satisfy min_hours < a < delta_hours. Each eligible trainee is selected with probability p = move_probability.",
    "Selected trainees draw one of the listed increments with equal probability and add it to their natural hours. Everyone else keeps their natural hours.",
    conversion),
    c(delta_hours = 15, move_probability = 21, increments_hours = 29, eligible_trainees = 21,
      expected_recipients = 24, mean_added_weeks_per_trainee = 33))
  run_settings <- data.frame(
    policy = "random_extension", min_hours = settings$min_hours, increments_hours = increments,
    target_hours = paste(settings$target_hours, collapse = ", "),
    allocation_chances = paste(settings$move_probability, collapse = ", "),
    estimator = "PDML_minimax_RKHS", folds = settings$folds, inner_folds = settings$inner_folds,
    seed = settings$seed, n_rbf = as.character(settings$n_rbf),
    lambda_multipliers = paste(settings$lambda_multipliers, collapse = ", "),
    gamma = if (length(settings$gamma) == 1L) settings$gamma else paste(settings$gamma, collapse = ", "),
    degree = settings$degree, bandwidth = settings$bandwidth,
    stringsAsFactors = FALSE)
  write_sheet("Run settings", "JobCorpsSettings", run_settings, "Cross-fitted PDML settings", c(
    "Outer folds separate bridge fitting from effect estimation. Inner folds select the regularization penalties.",
    "The seed fixes the fold assignments and Gaussian kernel landmarks.",
    "The support count gives eligible trainees who lack a peer in their age, sex and employment group within 40 hours of at least one possible extended dose."),
    c(policy = 22, target_hours = 46, allocation_chances = 24, estimator = 26, n_rbf = 15,
      increments_hours = 29, lambda_multipliers = 23), wrap = TRUE)
  # openxlsx 4.2.8.1 reserves drawing links even for these table-only sheets.
  # An XLSX reader that resolves every relationship otherwise looks for
  # drawing files which the writer never creates.
  if (all(lengths(wb$drawings) == 0L)) {
    wb$worksheets_rels <- lapply(wb$worksheets_rels, function(links)
      links[!grepl("../drawings/", links, fixed = TRUE)])
    wb$Content_Types <- wb$Content_Types[!grepl("/xl/drawings/", wb$Content_Types, fixed = TRUE)]
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}
