# Read the supplied full-cohort extract. The row key identifies a row in
# this release only. No code from the input ZIP needs to be executed.
read_jobcorps <- function(archive) {
  member <- "Job_Corps/data/job_corps_full.csv"
  extracted <- tempfile("jobcorps-")
  on.exit(unlink(extracted, recursive = TRUE))
  csv <- utils::unzip(archive, files = member, exdir = extracted)
  if (length(csv) != 1L || !file.exists(csv)) stop("Full Job Corps CSV is missing from the supplied archive.")
  d <- read.csv(csv, check.names = FALSE)
  stopifnot(nrow(d) == 10775L, ncol(d) == 69L,
            identical(d$source_row, seq_len(nrow(d))),
            sum(d$d > 0) == 4000L, sum(d$d == 0) == 6775L,
            all(is.finite(d$d) & d$d >= 0),
            all(is.finite(d$m) & d$m >= 0 & d$m <= 100),
            all(is.finite(d$y) & d$y >= 0 & d$y == floor(d$y)),
            all(d$e12 %in% 0:4),
            all(d$e12missdum == (d$e12 == 0)),
            all(d$i1 %in% 0:1))
  d$A <- d$d / 40
  d$M <- d$m
  d$Y <- d$y
  d
}

jobcorps_inputs <- function(d, specification = "discussion_all") {
  stopifnot(identical(specification, "discussion_all"))
  d <- d[d$A > 0, , drop = FALSE]
  # The supplied design's pre-exposure controls and released missing flags.
  x <- c("age", "female", "race_white", "race_black", "race_hispanic",
         "hgrd", "hgrdmissdum", "educ_geddiploma", "educ_hsdiploma",
         "ntv_engl", "haschldY0", "mwearn", "peopleathome",
         "peopleathomemissdum", "g10", "g10missdum", "h1_fair_poor")
  # Level 1 is the reference; retain trainees missing recruiter discussion time.
  z <- c(paste0("e12_level", 2:4), "e12missdum")
  for (i in 2:4) d[[paste0("e12_level", i)]] <- as.integer(d$e12 == i)
  list(dat = d, x = x, z = z, w = "i1")
}

# For eligible trainees, check that each possible new dose has another
# trainee within 40 hours in the same age, sex and employment group.
jobcorps_support <- function(d, settings) {
  age_group <- cut(d$age, c(-Inf, 17, 19, Inf))
  work_group <- cut(d$M, c(-Inf, 0, 25, 50, 75, 99.999, Inf))
  strata <- split(seq_len(nrow(d)), interaction(age_group, d$female, work_group, drop = TRUE))
  lacks_any_peer <- logical(nrow(d))
  for (h in settings$increments_hours) {
    assigned <- d$d + h
    tolerance <- 16 * .Machine$double.eps * pmax(40, abs(assigned))
    for (i in strata) {
      natural <- sort(d$d[i])
      lo <- assigned[i] - 40 - tolerance[i]
      hi <- assigned[i] + 40 + tolerance[i]
      count <- findInterval(hi, natural) - findInterval(lo, natural, left.open = TRUE)
      count <- count - as.integer(d$d[i] >= lo & d$d[i] <= hi)
      lacks_any_peer[i] <- lacks_any_peer[i] | count == 0L
    }
  }
  unsupported <- vapply(settings$target_hours, function(delta)
    sum(jc_target_eligible(d$d, delta, settings$min_hours) & lacks_any_peer), integer(1))
  data.frame(delta_hours = settings$target_hours, min_hours = settings$min_hours,
    increments_hours = paste(settings$increments_hours, collapse = ", "),
    n_without_nearby_trainee = unsupported)
}

jobcorps_policy_selections <- function(d, settings) {
  p <- settings$move_probability
  do.call(rbind, lapply(settings$target_hours, function(delta) {
    eligible <- jc_target_eligible(d$d, delta, settings$min_hours)
    expected_recipients <- p * sum(eligible)
    data.frame(delta_hours = delta, move_probability = p, min_hours = settings$min_hours,
      increments_hours = paste(settings$increments_hours, collapse = ", "),
      eligible_trainees = sum(eligible), expected_recipients = expected_recipients,
      mean_added_weeks_per_trainee = expected_recipients * mean(settings$increments_hours) / (40 * nrow(d)))
  }))
}

run_jobcorps_application <- function(app, settings) {
  started <- Sys.time()
  if (!requireNamespace("openxlsx", quietly = TRUE))
    stop("Excel export requires the R package openxlsx. Run install.packages('openxlsx') once.")
  if (!identical(settings$policy, "random_extension") || !identical(settings$specifications, "discussion_all"))
    stop("Use the random extension with the discussion_all proxies.")
  raw <- read_jobcorps(file.path(app, "data", "Job_Corps_data_and_design.zip"))
  inputs <- jobcorps_inputs(raw, settings$specifications)
  d <- inputs$dat
  fit_controls <- c("min_hours", "target_hours", "increments_hours", "move_probability",
                    "folds", "inner_folds", "seed", "degree", "bandwidth", "n_rbf", "lambda_multipliers", "gamma")
  missing_controls <- setdiff(fit_controls, names(settings))
  settings[missing_controls] <- lapply(formals(estimate_jobcorps_target)[missing_controls], eval)
  message(sprintf("Fitting the random extension for %d trainees at %d upper thresholds and %d probabilities.",
                  nrow(d), length(settings$target_hours), length(settings$move_probability)))
  fit <- do.call(estimate_jobcorps_target, c(inputs, settings[fit_controls]))
  label_spec <- function(tbl) {
    data.frame(specification = rep(settings$specifications, nrow(tbl)), tbl, check.names = FALSE)
  }
  effects <- label_spec(fit$estimates)
  for (column in c("estimate", "se", "lower", "upper"))
    effects[[paste0(column, "_per_100")]] <- 100 * effects[[column]]
  cohort <- data.frame(specification = settings$specifications,
    raw_positive = sum(raw$A > 0), raw_zero = sum(raw$A == 0), included_positive = nrow(d), included_zero = 0L,
    x_columns = paste(inputs$x, collapse = " "), z_columns = paste(inputs$z, collapse = " "),
    w_columns = paste(inputs$w, collapse = " "))

  run_dir <- .sim_new_run_directory(file.path(app, "results"), started)
  dest <- file.path(run_dir, "Job_Corps_effects_and_proxy_selections.xlsx")
  staged <- file.path(run_dir, ".pending.xlsx")
  published <- FALSE
  on.exit({
    if (!published) unlink(dest)
    unlink(staged)
    if (!published && !length(list.files(run_dir, all.files = TRUE, no.. = TRUE)))
      unlink(run_dir, recursive = TRUE)
  }, add = TRUE)
  write_jobcorps_workbook(staged, effects, cohort, settings,
                          dose_support = label_spec(jobcorps_support(d, settings)),
                          proxy_diagnostics = label_spec(fit$proxy_diagnostics),
                          policy_selections = jobcorps_policy_selections(d, settings))
  published <- suppressWarnings(file.rename(staged, dest))
  if (!published && !file.exists(dest))
    published <- file.copy(staged, dest, overwrite = FALSE)
  if (!published) stop("Cannot save the results workbook in ", run_dir)
  message("Results saved in ", dest)
  invisible(dest)
}
