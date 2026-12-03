# Run with Rscript tests/test_diaz_hejazi.R, or from tests/run_tests.R.
run_diaz_hejazi_tests <- function(project_dir) {
  for (module in c("dgp", "features", "conventional", "diaz_hejazi")) {
    source(file.path(project_dir, "R", paste0(module, ".R")), local = environment())
  }
  cfg <- dgp_config()
  full <- simulate_stochastic_dgp(700, cfg, seed = 61174, include_latent = TRUE)
  tr <- full[1:500, , drop = FALSE]
  te <- full[501:700, , drop = FALSE]

  # Two-coordinate Gaussian feature integrals against independent quadrature.
  map <- fit_feature_map(tr, c("A", "M", "X"), degree = 3L,
                          n_rbf = 6L, seed = 214)
  qn <- 35L
  jacobi <- matrix(0, qn, qn)
  jacobi[cbind(seq_len(qn - 1L), 2:qn)] <- sqrt(seq_len(qn - 1L))
  eig <- eigen(jacobi + t(jacobi), symmetric = TRUE)
  nodes <- eig$values
  weights <- eig$vectors[1L, ]^2
  for (i in c(1L, 38L)) {
    dat <- te[i, , drop = FALSE]
    analytic <- dh_expected_features(map, dat,
      means = list(A = 0.4, M = -0.3), variances = list(A = 0.8, M = 1.1))
    grid <- expand.grid(ia = seq_len(qn), im = seq_len(qn))
    copies <- dat[rep(1L, nrow(grid)), , drop = FALSE]
    copies$A <- 0.4 + sqrt(0.8) * nodes[grid$ia]
    copies$M <- -0.3 + sqrt(1.1) * nodes[grid$im]
    quadrature <- colSums(eval_features(map, copies) *
                           (weights[grid$ia] * weights[grid$im]))
    stopifnot(max(abs(drop(analytic) - quadrature)) < 1e-7)
  }
  stopifnot(max(abs(dh_expected_features(map, te) - eval_features(map, te))) < 1e-10,
            max(abs(dh_expected_features(map, te,
              means = list(A = te$A), variances = list(A = 0)) -
                eval_features(map, te))) < 1e-10)

  # Verify the exposure-law EIF correction using an exactly quadratic outcome.
  # Omitting phi-c changes individual scores and is detected by this check.
  exact_outcome <- function(d) 1 + 2 * d$A + 3 * d$M + 4 * d$A * d$M + d$A^2
  tr$Y <- exact_outcome(tr)
  te$Y <- exact_outcome(te)
  fit <- fit_diaz_hejazi_fold(tr, te, cfg = cfg, adjust = "X",
                              n_rbf = 0L, outcome_ridge = 1e-12)
  g <- dh_normal_fit(tr, te, "A", "X")
  mediator <- dh_normal_fit(tr, te, "M", "X")
  kp <- policy_parameters(te, 0.5, cfg)
  ga <- g$mean + kp$shift
  va <- g$variance + kp$variance
  ka <- kp$mean
  mm <- mediator$mean
  b <- 1 + 2 * ga + 3 * te$M + 4 * ga * te$M + ga^2 + va
  phi <- 1 + 2 * ka + 3 * mm + 4 * ka * mm + ka^2 + kp$variance
  cc <- 1 + 2 * ga + 3 * mm + 4 * ga * mm + ga^2 + va
  stopifnot(max(abs(fit$components$theta$m - te$Y)) < 1e-7,
            max(abs(fit$components$theta$policy_mean - b)) < 1e-7,
            max(abs(fit$components$theta$treatment_correction - (phi - cc))) < 1e-7,
            max(abs(fit$scores[, "theta"] - (b + phi - cc))) < 1e-6,
            sd(phi - cc) > 0.1)

  # A nonlinear mediator mean must be allowed in both feasible and oracle
  # density regressions. The coefficient is estimated, not supplied from cfg.
  # An independent orthogonal residual gives an exact mean-basis check.
  x_train <- seq(-3, 3, length.out = 500)
  sine_design <- cbind(1, x_train, sin(x_train))
  noise <- qr.resid(qr(sine_design), cos(2.3 * x_train))
  sine_train <- data.frame(X = x_train,
    M = .7 + .4 * x_train + .9 * sin(x_train) + noise)
  sine_test <- data.frame(X = c(-2.7, -.8, .4, 2.5))
  sine_fit <- dh_normal_fit(sine_train, sine_test, "M", "X", nonlinear_x = TRUE)
  expected_mean <- .7 + .4 * sine_test$X + .9 * sin(sine_test$X)
  stopifnot(max(abs(sine_fit$mean - expected_mean)) < 1e-12,
    abs(sine_fit$coefficients["sin_X"] - .9) < 1e-12,
    max(abs(dh_normal_fit(sine_train, sine_test, "M", "X")$mean - expected_mean)) > .1)

  nonlinear_cfg <- dgp_config(yam = 0, am = .15, rho = 1, m_sin_a = 0)
  nonlinear_data <- simulate_stochastic_dgp(700, nonlinear_cfg, seed = 7193,
                                            include_latent = TRUE)
  nonlinear_train <- nonlinear_data[1:500, , drop = FALSE]
  nonlinear_test <- nonlinear_data[501:700, , drop = FALSE]
  nonlinear_train$Y <- exact_outcome(nonlinear_train)
  nonlinear_test$Y <- exact_outcome(nonlinear_test)
  for (adjust in list("X", c("X", "Z", "W", "U"))) {
    nonlinear_fit <- fit_diaz_hejazi_fold(nonlinear_train, nonlinear_test,
      cfg = nonlinear_cfg, adjust = adjust, n_rbf = 0L, outcome_ridge = 1e-12)
    gaussian_a <- dh_normal_fit(nonlinear_train, nonlinear_test, "A", adjust)
    gaussian_e <- dh_normal_fit(nonlinear_train, nonlinear_test, "A", c("M", adjust), TRUE)
    gaussian_m <- dh_normal_fit(nonlinear_train, nonlinear_test, "M", adjust, TRUE)
    policy <- policy_parameters(nonlinear_test, .5, nonlinear_cfg)
    ga <- gaussian_a$mean + policy$shift
    va <- gaussian_a$variance + policy$variance
    ratio <- exp(dnorm(nonlinear_test$A, ga, sqrt(va), log = TRUE) -
      dnorm(nonlinear_test$A, gaussian_e$mean, sqrt(gaussian_e$variance), log = TRUE))
    ka <- policy$mean
    mm <- gaussian_m$mean
    phi <- 1 + 2 * ka + 3 * mm + 4 * ka * mm + ka^2 + policy$variance
    cc <- 1 + 2 * ga + 3 * mm + 4 * ga * mm + ga^2 + va
    stopifnot(max(abs(nonlinear_fit$components$theta$ratio - ratio)) < 1e-12,
      max(abs(nonlinear_fit$components$theta$treatment_correction - (phi - cc))) < 1e-6)
  }

  # With sin(A) in the mediator, M|L and A|M,L are not Gaussian. Verify the
  # mixture density against adaptive integration and the EIF correction
  # against an independently calculated mean of that mixture.
  nonlinear_a_cfg <- dgp_config(yam = 0, am = .15, rho = 1)
  nonlinear_a_data <- simulate_stochastic_dgp(700, nonlinear_a_cfg, seed = 7194,
                                              include_latent = TRUE)
  nonlinear_train <- nonlinear_a_data[1:500, , drop = FALSE]
  nonlinear_test <- nonlinear_a_data[501:700, , drop = FALSE]
  nonlinear_train$Y <- exact_outcome(nonlinear_train)
  nonlinear_test$Y <- exact_outcome(nonlinear_test)
  for (adjust in list("X", c("X", "Z", "W", "U"))) {
    nonlinear_fit <- fit_diaz_hejazi_fold(nonlinear_train, nonlinear_test,
      cfg = nonlinear_a_cfg, adjust = adjust, n_rbf = 0L, outcome_ridge = 1e-12)
    gaussian_a <- dh_normal_fit(nonlinear_train, nonlinear_test, "A", adjust)
    conditional_m <- dh_normal_fit(nonlinear_train, nonlinear_test, "M", c("A", adjust), TRUE, TRUE)
    mixture <- dh_mediator_mixture(nonlinear_train, nonlinear_test, adjust, gaussian_a, TRUE)
    mixture64 <- dh_mediator_mixture(nonlinear_train, nonlinear_test, adjust, gaussian_a, TRUE, 64L)
    stopifnot(max(abs(mixture$log_density - mixture64$log_density)) < 1e-7)
    base <- conditional_m$mean - conditional_m$coefficients["A"] * nonlinear_test$A -
      conditional_m$coefficients["sin_A"] * sin(nonlinear_test$A)
    expected_m <- base + conditional_m$coefficients["A"] * gaussian_a$mean +
      conditional_m$coefficients["sin_A"] * exp(-gaussian_a$variance / 2) * sin(gaussian_a$mean)
    stopifnot(max(abs(drop(mixture$means %*% mixture$weights) - expected_m)) < 1e-10)
    for (i in unique(c(1L, 38L, which.max(abs(nonlinear_test$M)), which.max(abs(nonlinear_test$A))))) {
      integral <- integrate(function(a) {
        conditional_mean <- base[i] + conditional_m$coefficients["A"] * a +
          conditional_m$coefficients["sin_A"] * sin(a)
        dnorm(nonlinear_test$M[i], conditional_mean, sqrt(conditional_m$variance)) *
          dnorm(a, gaussian_a$mean[i], sqrt(gaussian_a$variance))
      }, -Inf, Inf, rel.tol = 1e-10)$value
      stopifnot(abs(exp(mixture$log_density[i]) - integral) < 1e-8,
        abs(mixture$log_density[i] - log(integral)) < 1e-7)
    }
    policy <- policy_parameters(nonlinear_test, .5, nonlinear_a_cfg)
    ga <- gaussian_a$mean + policy$shift
    va <- gaussian_a$variance + policy$variance
    ka <- policy$mean
    phi <- 1 + 2 * ka + 3 * expected_m + 4 * ka * expected_m + ka^2 + policy$variance
    cc <- 1 + 2 * ga + 3 * expected_m + 4 * ga * expected_m + ga^2 + va
    log_e <- dnorm(nonlinear_test$A, gaussian_a$mean, sqrt(gaussian_a$variance), log = TRUE) +
      mixture$log_conditional - mixture$log_density
    ratio <- exp(dnorm(nonlinear_test$A, ga, sqrt(va), log = TRUE) - log_e)
    mixture_map <- fit_feature_map(nonlinear_train, c("A", "M", adjust), degree = 2L,
                                    n_rbf = 6L, seed = 418L, kernel = "feature")
    for (distribution in list(list(mean = ka, variance = policy$variance),
                              list(mean = ga, variance = va))) {
      integral32 <- dh_mixture_expected_features(mixture_map, nonlinear_test,
        distribution$mean, distribution$variance, mixture)
      integral64 <- dh_mixture_expected_features(mixture_map, nonlinear_test,
        distribution$mean, distribution$variance, mixture64)
      nodewise <- matrix(0, nrow(nonlinear_test), mixture_map$n_features)
      for (j in seq_along(mixture$weights)) {
        nodewise <- nodewise + mixture$weights[j] * dh_expected_features(mixture_map, nonlinear_test,
          means = list(A = distribution$mean, M = mixture$means[, j]),
          variances = list(A = distribution$variance, M = mixture$variance))
      }
      stopifnot(max(abs(integral32 - integral64)) < 1e-7,
        max(abs(integral32 - nodewise)) < 1e-12)
    }
    stopifnot(max(abs(nonlinear_fit$components$theta$ratio - ratio)) < 1e-12,
      max(abs(nonlinear_fit$components$theta$treatment_correction - (phi - cc))) < 1e-6,
      all(nonlinear_fit$diagnostics$mediator_density == "Gaussian mixture over A|L"))
  }

  # Feasible fitting cannot read latent U or exogenous errors.
  tr <- full[1:500, , drop = FALSE]
  te <- full[501:700, , drop = FALSE]
  fit <- fit_diaz_hejazi_fold(tr, te, cfg = cfg, n_rbf = 5L, seed = 901)
  tr$U <- tr$U + 1e6
  te$U <- te$U - 1e6
  observed <- c("X", "Z", "W", "A", "M", "Y")
  changed <- fit_diaz_hejazi_fold(tr[observed], te[observed], cfg = cfg,
                                  n_rbf = 5L, seed = 901)
  stopifnot(identical(fit$scores, changed$scores),
            all(is.finite(fit$scores)), all(!fit$diagnostics$weights_clipped))

  # The identity kernel for psi is pointwise Y; DH theta still redraws A
  # independently of natural M given L and must NOT be forced equal to Y.
  identity <- fit_diaz_hejazi_fold(tr[observed], te[observed], delta = 0,
                                   cfg = cfg, n_rbf = 3L, seed = 31)
  stopifnot(max(abs(identity$scores[, "psi"] - te$Y)) < 1e-9,
            max(abs(identity$scores[, "theta"] - te$Y)) > 1e-3)

  # Aligned primary scenario has the same causal targets for all adjustments.
  aligned <- dgp_config(yam = 0, am = 0.15)
  for (adjust in list("X", c("X", "Z", "W"), c("X", "Z", "W", "U"))) {
    stopifnot(max(abs(truth_diaz_hejazi(0.5, aligned, adjust) -
                       truth_stochastic_dgp(0.5, aligned))) < 1e-12)
  }
  # Baseline is an explicit counterexample to silently substituting targets.
  stopifnot(abs(truth_diaz_hejazi(0, cfg, c("X", "Z", "U"))["theta"] -
                  truth_stochastic_dgp(0, cfg)["mu"] + cfg$yam * cfg$am) < 1e-12)
  # An ordinary Gaussian DGP does not guarantee finite-variance inverse weights.
  # The original am=.5 scenario fails this test for X-only DH, while the aligned
  # primary am=.15 setting has finite second moments for every adjustment.
  moments <- dh_policy_moment_diagnostics(0.5, cfg, "X")
  stopifnot(!moments$finite_second_moment[moments$target == "theta"])
  for (adjust in list("X", c("X", "Z", "W"), c("X", "Z", "W", "U"))) {
    stopifnot(all(dh_policy_moment_diagnostics(0.5, aligned, adjust)$finite_second_moment))
  }
  # Direct Z -> A affects A's residual covariance when Z is omitted, even
  # when U is observed. Compare the generic covariance to hand-derived values.
  az <- if (is.null(cfg$az)) 0 else cfg$az
  b <- cfg$au + az
  c_z <- az * cfg$tau_z
  residual_u_variance <- 1 - cfg$xu^2
  sigma_x <- dh_conditional_covariance(cfg, adjust = "X")
  sigma_xu <- dh_conditional_covariance(cfg, adjust = c("X", "U"))
  sigma_full <- dh_conditional_covariance(cfg, adjust = c("X", "Z", "W", "U"))
  stopifnot(abs(sigma_x["A", "A"] - (1 + b^2 * residual_u_variance + c_z^2)) < 1e-12,
    abs(sigma_x["A", "U"] - b * residual_u_variance) < 1e-12,
    abs(sigma_x["A", "M"] - (cfg$am * (1 + b^2 * residual_u_variance + c_z^2) +
      cfg$mu * b * residual_u_variance)) < 1e-12,
    abs(sigma_xu["A", "A"] - (1 + c_z^2)) < 1e-12,
    sigma_xu["A", "U"] == 0,
    abs(sigma_full["A", "A"] - 1) < 1e-12,
    abs(sigma_full["A", "M"] - cfg$am) < 1e-12)

  # Structural Monte Carlo validates the DIFFERENCE between independent-redraw
  # and coupled truths, including the sine-mediator correction. Pairing cancels
  # outcome noise. Its tolerance is based on the observed Monte Carlo error.
  nonlinear <- dgp_config(rho = 1)
  dat <- simulate_stochastic_dgp(40000, nonlinear, seed = 41221, include_latent = TRUE)
  kp <- policy_parameters(dat, 0.5, nonlinear)
  coupled <- structural_policy_values(dat, 0.5, nonlinear)
  az <- if (is.null(nonlinear$az)) 0 else nonlinear$az
  ax <- .5 + .3 * az
  b <- nonlinear$au + az
  c_z <- az * nonlinear$tau_z
  xu <- nonlinear$xu
  residual_u_variance <- 1 - xu^2
  for (adjust in list("X", c("X", "U"), c("X", "Z", "W"), c("X", "Z", "W", "U"))) {
    # Independent conditional-distribution derivation, without calling the
    # production covariance helper or truth function.
    if (identical(adjust, "X")) {
      natural_mean <- (ax + b * xu) * dat$X
      natural_variance <- 1 + b^2 * residual_u_variance + c_z^2
    } else if (identical(adjust, c("X", "U"))) {
      natural_mean <- ax * dat$X + b * dat$U
      natural_variance <- 1 + c_z^2
    } else {
      latent_variance <- if ("U" %in% adjust) 0 else
        1 / (1 / residual_u_variance + 1 / nonlinear$tau_z^2 + 1 / nonlinear$tau_w^2)
      u_mean <- if ("U" %in% adjust) dat$U else latent_variance *
        (xu * dat$X / residual_u_variance +
         (dat$Z - .3 * dat$X) / nonlinear$tau_z^2 +
         (dat$W - .3 * dat$X) / nonlinear$tau_w^2)
      natural_mean <- .5 * dat$X + nonlinear$au * u_mean + az * dat$Z
      natural_variance <- 1 + nonlinear$au^2 * latent_variance
    }
    a_mean <- natural_mean + kp$shift
    a_variance <- natural_variance + kp$variance
    theta <- outcome_structural(a_mean, dat$M, dat$U, dat$W, dat$X,
      dat$eps_Y, nonlinear) + .1 * a_variance +
      nonlinear$rho * .3 * expm1(-a_variance / 2) * sin(a_mean)
    psi <- numeric(nrow(dat))
    for (j in seq_along(nodes)) {
      a_draw <- a_mean + sqrt(a_variance) * nodes[j]
      m_draw <- nonlinear$am * a_draw + nonlinear$mu * dat$U + .3 * dat$X +
        nonlinear$rho * (nonlinear$m_sin_x * sin(dat$X) + nonlinear$m_sin_a * sin(a_draw)) + dat$eps_M
      psi <- psi + weights[j] * outcome_structural(a_draw, m_draw, dat$U,
        dat$W, dat$X, dat$eps_Y, nonlinear)
    }
    differences <- cbind(theta = theta - coupled[, "theta"], psi = psi - coupled[, "psi"])
    predicted <- (truth_diaz_hejazi(.5, nonlinear, adjust) -
      truth_stochastic_dgp(.5, nonlinear))[colnames(differences)]
    mcse <- apply(differences, 2L, sd) / sqrt(nrow(dat))
    stopifnot(all(abs(colMeans(differences) - predicted) < 5 * mcse + 1e-8))
  }
  cat("Diaz-Hejazi EIF, nonlinear mean basis, mediator mixture integration,",
      "U-to-X covariance, target alignment, and truth tests passed.\n")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) != 1L) stop("Run this file with Rscript.")
  run_diaz_hejazi_tests(dirname(dirname(normalizePath(script))))
}
