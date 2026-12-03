# For natural hours a and I = 1(min_hours < a < target_hours), the lottery
# keeps a with probability 1-p*I and assigns each a+h with probability p*I/|H|.
jc_target_eligible <- function(hours, target_hours, min_hours = 800) {
  tolerance <- 16 * .Machine$double.eps * max(40, target_hours)
  lower <- if (min_hours == 0) 0 else min_hours + 16 * .Machine$double.eps * max(40, min_hours)
  hours > lower & hours < target_hours - tolerance
}

# A is stored in 40-hour weeks. Both the treatment-bridge critic and held-out
# outcome prediction integrate over every possible dose while holding M fixed.
jc_target_change <- function(map, dat, natural, delta_hours, increments_hours, min_hours) {
  rows <- which(jc_target_eligible(40 * dat$A, delta_hours, min_hours))
  if (!length(rows)) return(list(rows = rows, change = natural[rows, , drop = FALSE]))
  assigned <- dat[rows, , drop = FALSE]
  hours <- 40 * assigned$A
  expected <- matrix(0, length(rows), ncol(natural))
  for (h in increments_hours) {
    assigned$A <- (hours + h) / 40
    expected <- expected + eval_features(map, assigned)
  }
  expected <- expected / length(increments_hours)
  list(rows = rows, change = expected - natural[rows, , drop = FALSE])
}

jc_target_fold_scores <- function(train, test, x, z, w, targets, direct, control, fold_seed) {
  mediator <- if (direct) "M"
  landmarks <- resolve_rbf_count(control$n_rbf, nrow(train))
  map <- function(vars, seed) fit_feature_map(train, vars, control$degree, landmarks,
    control$bandwidth, seed, kernel = "nystrom")
  hm <- map(c(w, "A", mediator, x), fold_seed + 101L)
  qm <- map(c(z, "A", mediator, x), fold_seed + 211L)
  H <- eval_features(hm, train)
  Q <- eval_features(qm, train)
  Hv <- eval_features(hm, test)
  Qv <- eval_features(qm, test)
  inner <- balanced_folds(nrow(train), control$inner_folds, fold_seed + 17L)
  lambda <- control$lambda_multipliers / nrow(train)
  h <- tune_minimax_bridge(H, Q, train$Y, inner, lambda, control$gamma)$fit$coef
  residual <- test$Y - drop(Hv %*% h)

  # Restricted minimax estimation only needs the mean policy critic within
  # each inner fold. Accumulate it one target at a time to bound memory.
  inner_ids <- unique(inner)
  fold_sizes <- tabulate(match(inner, inner_ids), nbins = length(inner_ids))
  moments <- lapply(inner_ids, function(id) matrix(0, ncol(H), length(targets)))
  outcome_change <- matrix(0, nrow(test), length(targets))
  # The extension menu is shared by every eligible threshold. Compute each
  # trainee's expected change once, then apply eligibility for each target.
  changes <- function(dat, observed) {
    full <- jc_target_change(hm, dat, observed, max(targets), control$increments_hours, control$min_hours)
    hours <- 40 * dat$A[full$rows]
    function(delta) {
      keep <- jc_target_eligible(hours, delta, control$min_hours)
      list(rows = full$rows[keep], change = full$change[keep, , drop = FALSE])
    }
  }
  train_change <- changes(train, H)
  test_change <- changes(test, Hv)
  for (j in seq_along(targets)) {
    training <- train_change(targets[j])
    if (length(training$rows)) {
      group <- match(inner[training$rows], inner_ids)
      sums <- rowsum(training$change, group)
      for (row in seq_len(nrow(sums))) {
        id <- as.integer(rownames(sums)[row])
        moments[[id]][, j] <- sums[row, ] / fold_sizes[id]
      }
    }
    held_out <- test_change(targets[j])
    outcome_change[held_out$rows, j] <- drop(held_out$change %*% h)
  }
  # The first Q column is 1 and its coefficient is unpenalized. Translating
  # q = 1 + r leaves the simulation's minimax objective and validation loss
  # unchanged when the treatment RHS is translated from K H to (K - I) H.
  r <- tune_minimax_treatment_grid(Q, H, list(by_fold = moments), inner,
    lambda, control$gamma)$coef
  # The simulation's held-out score K h + q (Y - h), minus the natural Y.
  contrast <- outcome_change + (Qv %*% r) * residual
  if (any(!is.finite(contrast))) stop("Nonfinite held-out PDML score.")
  contrast
}

estimate_jobcorps_target <- function(dat, x, z, w, target_hours = seq(1600, 2000, by = 50),
                                     move_probability = c(.50, .75, .90),
                                     folds = 5L, inner_folds = 3L, seed = 304001L,
                                     n_rbf = "auto", lambda_multipliers = c(.001, .1, 10),
                                     gamma = .01, degree = 2L, bandwidth = 1.5,
                                     increments_hours = c(320, 480, 640), min_hours = 800) {
  vars <- c("A", "M", "Y", x, z, w)
  if (!is.data.frame(dat) || !length(z) || !length(w) || anyDuplicated(vars) ||
      !all(vars %in% names(dat)) || !all(vapply(dat[vars], is.numeric, logical(1))) ||
      any(!is.finite(dat$A)) || any(dat$A < 0))
    stop("Supply distinct numeric A, M, Y, X, Z and W columns with valid doses.")
  valid_grid <- function(v) is.numeric(v) && is.null(dim(v)) && length(v) > 0L &&
    all(is.finite(v)) && !anyDuplicated(v)
  if (!valid_grid(target_hours) || any(target_hours <= 0) ||
      !valid_grid(move_probability) || any(move_probability <= 0 | move_probability >= 1))
    stop("Use distinct positive targets in hours and lottery chances strictly between 0 and 1.")
  if (!valid_grid(min_hours) || length(min_hours) != 1L || min_hours < 0 ||
      any(target_hours <= min_hours))
    stop("Use a nonnegative lower bound below every upper threshold of the randomized extension.")
  if (!valid_grid(increments_hours) || length(increments_hours) < 2L || any(increments_hours <= 0))
    stop("Supply at least two distinct positive extension lengths for the dose lottery.")
  trainee <- dat[dat$A > 0, vars, drop = FALSE]
  n <- nrow(trainee)
  if (!n || any(!is.finite(as.matrix(trainee)))) stop("Complete positive-dose observations are required.")
  hours <- 40 * trainee$A
  eligible <- jc_target_eligible(hours, max(target_hours), min_hours)
  if (any(hours[eligible] + max(increments_hours) > max(hours) + 16 * .Machine$double.eps * max(40, hours)))
    stop("The proposed increment would exceed the highest observed dose for eligible trainees.")
  whole <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v == floor(v)
  if (!whole(folds) || folds < 2L || folds > n || !whole(inner_folds) || inner_folds < 2L ||
      n - ceiling(n / folds) < 2 * inner_folds || !whole(seed) || seed < 0 ||
      seed + folds * 1009 + 211 > .Machine$integer.max ||
      !(identical(n_rbf, "auto") || (whole(n_rbf) && n_rbf >= 0 && n_rbf <= .Machine$integer.max)) ||
      !whole(degree) || degree < 0L || degree > 4L ||
      !is.numeric(bandwidth) || length(bandwidth) != 1L || !is.finite(bandwidth) || bandwidth <= 0 ||
      !valid_grid(lambda_multipliers) || any(lambda_multipliers <= 0) ||
      !valid_grid(gamma) || any(gamma < 0)) stop("Invalid PDML fitting controls or insufficient trainees.")
  control <- list(inner_folds = inner_folds, n_rbf = n_rbf, degree = degree,
                  bandwidth = bandwidth, lambda_multipliers = lambda_multipliers, gamma = gamma,
                  increments_hours = increments_hours, min_hours = min_hours)
  fold_ids <- balanced_folds(n, folds, seed)
  contrast <- array(NA_real_, dim = c(n, 2L, length(target_hours)),
                    dimnames = list(NULL, c("psi", "theta"), NULL))
  for (fold in seq_len(folds)) {
    message(sprintf("PDML: outer fold %d of %d", fold, folds))
    test_rows <- which(fold_ids == fold)
    train <- trainee[-test_rows, , drop = FALSE]
    test <- trainee[test_rows, , drop = FALSE]
    for (component in c("psi", "theta")) {
      contrast[test_rows, component, ] <- jc_target_fold_scores(train, test, x, z, w,
        target_hours, component == "theta", control, seed + 1009L * fold)
    }
  }
  result <- lapply(seq_along(target_hours), function(j) {
    delta <- target_hours[j]
    eligible <- jc_target_eligible(hours, delta, min_hours)
    mean_gain <- sum(eligible) * mean(increments_hours) / (40 * n)
    score <- cbind(psi = trainee$Y + contrast[, "psi", j],
                   theta = trainee$Y + contrast[, "theta", j], mu = trainee$Y)
    unit <- inference_from_scores(score, "PDML_minimax_RKHS")
    unit <- unit[match(c("PIE", "PIDE", "PIIE"), unit$target), ]
    # For p > 0 each person's contrast scales by p, including the residual
    # correction. The minimax validation losses scale by p^2 for every penalty.
    do.call(rbind, lapply(move_probability, function(p) data.frame(
      population = "positive_dose", delta_hours = delta, move_probability = p,
      effect = unit$target, n = n, n_positive = n, n_zero = 0L,
      n_eligible = sum(eligible), min_hours = min_hours,
      increments_hours = paste(increments_hours, collapse = ", "), mean_added_weeks = p * mean_gain,
      estimate = p * unit$estimate, se = p * unit$se, lower = p * unit$lower, upper = p * unit$upper)))
  })
  list(estimates = do.call(rbind, result), proxy_diagnostics = jc_proxy_diagnostics(trainee, x, z, w))
}

# Residualized correlations describe linear proxy relevance in the analytic
# sample. They do not test exclusion, completeness, or a causal model.
jc_proxy_diagnostics <- function(dat, x, z, w) {
  result <- lapply(c("psi", "theta"), function(target) {
    adjust <- cbind(intercept = 1, A = dat$A, A_squared = dat$A^2,
                    as.matrix(dat[x]))
    if (target == "theta") adjust <- cbind(adjust, M = dat$M)
    fit <- qr(adjust)
    rz <- qr.resid(fit, as.matrix(dat[z]))
    rw <- qr.resid(fit, as.matrix(dat[w]))
    rc <- suppressWarnings(cor(rz, rw))
    rows <- expand.grid(z = z, w = w, stringsAsFactors = FALSE)
    data.frame(target = target, rows, partial_correlation = as.vector(rc))
  })
  do.call(rbind, result)
}
