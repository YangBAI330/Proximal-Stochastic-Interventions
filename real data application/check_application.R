# Rscript "real data application/check_application.R" [workbook-or-run-directory]
# With no argument (or the results root), check the latest completed run.
# Check the effects, proxy choices and training offers against the published RData.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one workbook or run directory.")
script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
app <- if (length(script_file)) {
  dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", script_file[1L]), fixed = TRUE)))
} else normalizePath("real data application")
book_name <- "Job_Corps_effects_and_proxy_selections.xlsx"
latest_jobcorps_workbook <- function(root, book_name) {
  runs <- list.dirs(root, recursive = FALSE, full.names = FALSE)
  valid <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}_[0-9]{2}-[0-9]{2}-[0-9]{2}(_[0-9]+)?$", runs)
  runs <- runs[valid & file_test("-f", file.path(root, runs, book_name)) &
                 !file.exists(file.path(root, runs, ".pending.xlsx"))]
  if (!length(runs)) stop("No completed timestamped Job Corps run in ", root)
  # The unsuffixed name precedes _001, and _1000 follows _999.
  suffix <- substring(runs, 21L)
  sequence <- as.numeric(ifelse(nzchar(suffix), suffix, "0"))
  latest <- order(substr(runs, 1L, 19L), sequence, decreasing = TRUE)[1L]
  file.path(root, runs[latest], book_name)
}
result_root <- file.path(app, "results")
path <- if (length(args)) args[1L] else result_root
if (dir.exists(path)) {
  path <- if (identical(normalizePath(path), normalizePath(result_root, mustWork = FALSE))) {
    latest_jobcorps_workbook(path, book_name)
  } else file.path(path, book_name)
}
if (!file_test("-f", path)) stop("Cannot find the effects and proxy selections workbook at ", path)
if (file.exists(file.path(dirname(path), ".pending.xlsx"))) stop("Run is still being saved: ", path)
if (!requireNamespace("openxlsx", quietly = TRUE)) stop("Install openxlsx to check the workbook.")

check <- function(ok, message) {
  if (!isTRUE(all(ok))) stop(message, call. = FALSE)
}
close_to <- function(a, b, message) {
  check(length(a) == length(b) && all(is.finite(a)) && all(is.finite(b)) &&
        all(abs(a - b) <= 1e-10 * (1 + abs(b))), message)
}
read_sheet <- function(sheet, columns) {
  d <- openxlsx::read.xlsx(path, sheet, startRow = 6L, check.names = FALSE)
  missing <- setdiff(columns, names(d))
  if (length(missing)) stop(sheet, " is missing columns: ", paste(missing, collapse = ", "))
  d
}
source(file.path(app, "check_target_hours.R"), local = TRUE)

sheets <- c("Effects", "Proxy selections", "Policy selections", "Run settings")
check(identical(openxlsx::getSheetNames(path), sheets), "Unexpected workbook sheets.")
run <- read_sheet("Run settings", c("policy", "target_hours", "allocation_chances", "estimator",
  "min_hours", "increments_hours", "folds", "inner_folds", "seed", "n_rbf", "lambda_multipliers",
  "gamma", "degree", "bandwidth"))
check(nrow(run) == 1L && identical(run$policy, "random_extension") &&
      identical(run$estimator, "PDML_minimax_RKHS"), "Expected one cross-fitted PDML lottery.")
targets <- parse_setting_grid(run$target_hours)
chances <- parse_setting_grid(run$allocation_chances)
increments <- parse_setting_grid(run$increments_hours)
minimum <- run$min_hours
check(length(minimum) == 1L && is.finite(minimum) && minimum >= 0 &&
      length(targets) > 0L && all(is.finite(targets) & targets > minimum) && !anyDuplicated(targets) &&
      length(chances) > 0L && all(is.finite(chances) & chances > 0 & chances < 1) && !anyDuplicated(chances) &&
      length(increments) >= 2L && all(is.finite(increments) & increments > 0) && !anyDuplicated(increments),
      "Invalid recorded lottery settings.")

policy_key <- c("delta_hours", "move_probability")
effect_key <- c(policy_key, "effect")
point <- c("estimate_per_100", "se_per_100", "lower_per_100", "upper_per_100")
effects <- read_sheet("Effects", c(effect_key, point, "min_hours", "increments_hours",
  "n", "n_positive", "n_zero", "n_eligible", "mean_added_weeks", "n_without_nearby_trainee",
  "pointwise_excludes_zero"))
policies <- read_sheet("Policy selections", c(policy_key, "min_hours", "increments_hours",
  "eligible_trainees", "expected_recipients", "mean_added_weeks_per_trainee"))
proxy <- read_sheet("Proxy selections", c("raw_positive", "raw_zero",
  "included_positive", "included_zero", "x_columns", "z_columns", "w_columns"))

components <- c("PIE", "PIIE", "PIDE")
for (d in list(policies, effects)) {
  check(all(d$min_hours == minimum & d$increments_hours == run$increments_hours) &&
        setequal(d$delta_hours, targets) && setequal(d$move_probability, chances),
        "The reported policies and effects must have exactly the recorded lottery settings.")
}
check(!anyNA(policies[policy_key]) && !anyDuplicated(policies[policy_key]) &&
      nrow(policies) == length(targets) * length(chances) &&
      !anyNA(effects[effect_key]) && !anyDuplicated(effects[effect_key]) &&
      setequal(components, effects$effect) && nrow(effects) == 3L * nrow(policies),
      "Missing or duplicated policy or effect combination.")

raw_file <- file.path(app, "data", "JCdata.RData")
check(unname(tools::md5sum(raw_file)) == "58120e132dbd172265b13494dfd80781",
      "The input differs from the published V1 data.")
raw <- new.env(parent = emptyenv())
load(raw_file, envir = raw)
jc <- raw$JCdata
trainees <- jc[jc$d > 0, , drop = FALSE]
check(nrow(jc) == 10775 && nrow(trainees) == 4000 && sum(jc$d == 0) == 6775 &&
      nrow(proxy) == 1L && proxy$raw_positive == nrow(trainees) && proxy$raw_zero == sum(jc$d == 0) &&
      proxy$included_positive == nrow(trainees) && proxy$included_zero == 0 &&
      all(effects$n == nrow(trainees) & effects$n_positive == nrow(trainees) & effects$n_zero == 0),
      "Incorrect source or analytic population counts.")
fields <- function(value) strsplit(trimws(value), " +")[[1L]]
z <- c(paste0("e12_level", 2:4), "e12missdum")
check(setequal(fields(proxy$z_columns), z) && identical(fields(proxy$w_columns), "i1") &&
      !length(intersect(fields(proxy$x_columns), c(z, "i1"))),
      "Incorrect discussion proxy roles or missing-category encoding.")

mu <- effects$estimate_per_100
se <- effects$se_per_100
check(all(is.finite(mu)) && all(is.finite(se) & se >= 0), "Invalid estimate or standard error.")
close_to(effects$lower_per_100, mu - qnorm(.975) * se, "Incorrect lower Wald limit.")
close_to(effects$upper_per_100, mu + qnorm(.975) * se, "Incorrect upper Wald limit.")
check(effects$pointwise_excludes_zero == (effects$lower_per_100 > 0 | effects$upper_per_100 < 0),
      "Incorrect Wald zero-exclusion flag.")
for (delta in targets) {
  rows <- effects[effects$delta_hours == delta, ]
  reference <- rows[rows$move_probability == max(chances), ]
  reference <- reference[match(components, reference$effect), ]
  for (p in chances) {
    d <- rows[rows$move_probability == p, ]
    d <- d[match(components, d$effect), ]
    close_to(d$estimate_per_100[1L], sum(d$estimate_per_100[-1L]),
             "PIE must equal PIIE plus PIDE.")
    close_to(as.matrix(d[point]), p / max(chances) * as.matrix(reference[point]),
             "Incorrect scaling across allocation probabilities.")
  }
}

check_target_hours(trainees, effects, policies, increments, minimum)
fit <- refit_target_pdml(run, targets, chances, jc, app, increments, minimum)
key_rows <- function(d) paste(d$delta_hours, d$move_probability, d$effect, sep = "/")
idx <- match(key_rows(effects), key_rows(fit))
check(nrow(fit) == nrow(effects) && !anyNA(idx), "Missing policies or components in the RData refit.")
for (field in c("estimate", "se", "lower", "upper")) {
  compare_target_refit(effects[[paste0(field, "_per_100")]], 100 * fit[[field]][idx],
                       paste("RData PDML refit differs for", field))
}
message("Verified ", nrow(effects), " effect estimates and Wald intervals for ", nrow(policies),
        " lottery settings in ", normalizePath(path))
