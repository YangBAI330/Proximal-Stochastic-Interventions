# Independent checks of the training lottery against the simulation and published RData.
parse_setting_grid <- function(value) {
  suppressWarnings(as.numeric(strsplit(as.character(value), ",", fixed = TRUE)[[1L]]))
}

# The CSV and published RData differ slightly in decimal precision.
compare_target_refit <- function(a, b, message) {
  check(length(a) == length(b) && all(is.finite(a)) && all(is.finite(b)) &&
        all(abs(a - b) <= 1e-6 * (1 + abs(b))), message)
}

refit_target_pdml <- function(run, targets, chances, jc, app, increments_hours, min_hours) {
  project <- dirname(app)
  for (file in c("features.R", "minimax.R", "estimation.R"))
    source(file.path(project, "R", file), local = TRUE)
  source(file.path(app, "application.R"), local = TRUE)
  source(file.path(app, "target_hours.R"), local = TRUE)
  check_target_pdml_equivalence(project, estimate_jobcorps_target)
  jc$A <- jc$d / 40
  jc$M <- jc$m
  jc$Y <- jc$y
  controls <- c("folds", "inner_folds", "seed", "n_rbf", "lambda_multipliers",
                "gamma", "degree", "bandwidth")
  settings <- as.list(run[1L, controls, drop = FALSE])
  if (as.character(settings$n_rbf) != "auto") settings$n_rbf <- as.integer(settings$n_rbf)
  settings$lambda_multipliers <- parse_setting_grid(settings$lambda_multipliers)
  settings$gamma <- parse_setting_grid(settings$gamma)
  do.call(estimate_jobcorps_target, c(jobcorps_inputs(jc), settings,
    list(target_hours = targets, move_probability = chances,
         increments_hours = increments_hours, min_hours = min_hours)))$estimates
}

# Compare paired scores and Wald intervals to the simulation fitter. Its q
# bridge is fitted directly at each p, with all assigned feature maps averaged.
check_target_pdml_equivalence <- function(project, target_fit) {
  sim <- new.env(parent = environment())
  for (file in c("features.R", "minimax.R", "estimation.R"))
    sys.source(file.path(project, "R", file), envir = sim)
  increments <- c(320, 480, 640)
  minimum <- 800
  sim$policy_features <- function(map, dat, delta, cfg) {
    natural <- sim$eval_features(map, dat)
    hours <- 40 * dat$A
    eligible <- hours > minimum & hours < delta
    selected <- dat[eligible, , drop = FALSE]
    if (!nrow(selected)) return(natural)
    branch <- lapply(increments, function(h) {
      selected$A <- (hours[eligible] + h) / 40
      sim$eval_features(map, selected)
    })
    natural[eligible, ] <- (1 - cfg) * natural[eligible, , drop = FALSE] +
      cfg * Reduce(`+`, branch) / length(branch)
    natural
  }
  dat <- sim$with_local_seed(981L, {
    n <- 72L
    x <- rnorm(n)
    w <- rnorm(n)
    z <- w + rnorm(n, sd = .4)
    a <- rep(c(0, 799, 800, 900, 1599, 1600, 1800, 2400) / 40, length.out = n)
    m <- .04 * a + .2 * w + rnorm(n)
    data.frame(A = a, M = m, Y = .1 * a + .05 * a * m + .1 * w * a + x + rnorm(n),
               W = w, Z = z, X = x)
  })
  probabilities <- c(.5, .75, .9)
  target_hours <- 1600
  control <- sim$simulation_control(outer_folds = 3L, inner_folds = 2L, n_rbf = 4L,
    lambda_multipliers = c(.1, 10), gamma_grid = .01, methods = "PDML_minimax_RKHS")
  fit <- target_fit(dat, "X", "Z", "W", target_hours = target_hours,
    move_probability = probabilities, folds = control$outer_folds, inner_folds = control$inner_folds,
    seed = 417L, n_rbf = control$n_rbf, lambda_multipliers = control$lambda_multipliers,
    gamma = control$gamma_grid, degree = control$degree, bandwidth = control$bandwidth,
    increments_hours = increments, min_hours = minimum)$estimates
  for (p in probabilities) {
    benchmark <- sim$estimate_crossfit(dat[dat$A > 0, ], delta = target_hours, cfg = p,
      control = control, seed = 417L)
    check(nrow(benchmark$failures) == 0L, "The simulation PDML reference fit failed.")
    expected <- benchmark$estimates
    actual <- fit[fit$move_probability == p, ]
    check(nrow(actual) == 3L && setequal(actual$effect, c("PIE", "PIDE", "PIIE")),
          "The PDML fixture is missing a policy component.")
    indices <- match(actual$effect, expected$target)
    for (field in c("estimate", "se", "lower", "upper")) {
      close_to(actual[[field]], expected[[field]][indices],
               paste("The lottery fixture differs from the simulation PDML for", field))
    }
  }
}

check_target_hours <- function(trainees, effects, policies, increments, min_hours) {
  hours <- trainees$d
  strata <- interaction(cut(trainees$age, c(-Inf, 17, 19, Inf)), trainees$female,
    cut(trainees$m, c(-Inf, 0, 25, 50, 75, 99.999, Inf)), drop = TRUE)
  # Check each potential dose in each trainee's age, sex and employment group.
  # Count a trainee with several unsupported lottery branches just once.
  groups <- split(seq_along(hours), strata)
  all_branches_supported <- rep(TRUE, length(hours))
  for (h in increments) {
    assigned <- hours + h
    window <- 40 + 16 * .Machine$double.eps * pmax(40, assigned)
    nearby_peer <- logical(length(hours))
    for (indices in groups)
      nearby_peer[indices] <- vapply(indices, function(i)
        any(indices != i & abs(hours[indices] - assigned[i]) <= window[i]), logical(1))
    all_branches_supported <- all_branches_supported & nearby_peer
  }
  above_min <- if (min_hours == 0) hours > 0 else
    hours > min_hours + 16 * .Machine$double.eps * max(40, min_hours)
  for (delta in unique(policies$delta_hours)) {
    d <- effects[effects$delta_hours == delta, ]
    policy <- policies[policies$delta_hours == delta, ]
    eligible <- above_min & hours < delta - 16 * .Machine$double.eps * max(40, delta)
    check(all(hours[eligible] + max(increments) <= max(hours) + 16 * .Machine$double.eps * max(hours)),
          "A lottery branch would exceed the observed dose range.")
    check(d$n_without_nearby_trainee == sum(eligible & !all_branches_supported),
          paste("Incorrect peer support for the lottery at", delta, "hours."))
    check(all(d$n_eligible == sum(eligible)) && all(policy$eligible_trainees == sum(eligible)),
          paste("Incorrect number eligible at", delta, "hours."))
    gain <- mean(eligible) * mean(increments) / 40
    close_to(policy$expected_recipients, policy$move_probability * sum(eligible),
             "Incorrect expected number selected for the lottery.")
    close_to(policy$mean_added_weeks_per_trainee, policy$move_probability * gain,
             "Incorrect expected additional weeks in Policy selections.")
    close_to(d$mean_added_weeks, d$move_probability * gain,
             "Incorrect expected additional weeks in Effects.")
  }
}
