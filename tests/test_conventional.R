# Run from any directory:
# Rscript /path/to/proximal_stochastic_simulation/tests/test_conventional.R

run_conventional_tests <- function(project_dir) {
  source(file.path(project_dir, "R", "dgp.R"), local = environment())
  source(file.path(project_dir, "R", "features.R"), local = environment())
  source(file.path(project_dir, "R", "conventional.R"), local = environment())

  cfg <- dgp_config()
  full <- simulate_stochastic_dgp(600, cfg, seed = 6174,
                                  include_latent = TRUE)
  tr <- full[1:400, , drop = FALSE]
  te <- full[401:600, , drop = FALSE]

  # An identity intervention must give score Y observation by observation.
  identity <- fit_conventional_fold(tr, te, delta = 0, cfg = cfg,
                                    n_rbf = 5, seed = 91)
  stopifnot(max(abs(identity$scores$DR[, "psi"] - te$Y)) < 1e-10,
            max(abs(identity$scores$DR[, "theta"] - te$Y)) < 1e-10)
  identity_targeted <- target_conventional_cv(identity$components, te$Y)
  stopifnot(max(abs(identity_targeted$scores[, "psi"] - te$Y)) < 1e-10,
            max(abs(identity_targeted$scores[, "theta"] - te$Y)) < 1e-10,
            max(abs(identity_targeted$estimates - mean(te$Y))) < 1e-10)

  # With zero intervention variance the ratio reduces to the shift formula.
  deterministic <- cfg
  deterministic$noise_scale <- 0
  den <- conventional_density_fit(tr, te, c("M", "X", "Z", "W"),
                                  delta = 0.5, cfg = deterministic)
  shift <- policy_parameters(te, 0.5, deterministic)$shift
  expected_log_ratio <- (shift * (te$A - den$natural_mean) - 0.5 * shift^2) /
    den$sigma2
  stopifnot(max(abs(den$log_ratio - expected_log_ratio)) < 1e-12)
  # At zero kernel variance, K r is r evaluated at the deterministic shift.
  shifted_log_ratio <- (shift * (te$A + shift - den$natural_mean) -
                          0.5 * shift^2) / den$sigma2
  stopifnot(max(abs(den$log_policy_ratio - shifted_log_ratio)) < 1e-12)

  # The Gaussian policy integral of the clever covariate agrees with quadrature.
  den_gauss <- conventional_density_fit(tr, te, c("M", "X", "Z", "W"),
                                        delta = 0.5, cfg = cfg)
  kp <- policy_parameters(te, 0.5, cfg)
  v <- den_gauss$sigma2
  s2 <- kp$variance
  alpha <- s2 / (2 * v * (v + s2))
  for (i in c(1L, 77L, 199L)) {
    beta <- kp$shift[i] / (v + s2)
    constant <- -0.5 * log1p(s2 / v) - kp$shift[i]^2 / (2 * (v + s2))
    zmean <- te$A[i] - den_gauss$natural_mean[i] + kp$shift[i]
    quadrature <- integrate(function(e) {
      z <- zmean + sqrt(s2) * e
      exp(alpha * z^2 + beta * z + constant + dnorm(e, log = TRUE))
    }, -Inf, Inf, rel.tol = 1e-10)$value
    stopifnot(abs(quadrature - den_gauss$policy_ratio[i]) < 1e-9)
  }

  # Feasible fitting must be unchanged by latent columns or their values.
  feasible <- fit_conventional_fold(tr, te, cfg = cfg, n_rbf = 5, seed = 17)
  observed <- c("X", "Z", "W", "A", "M", "Y")
  feasible_observed <- fit_conventional_fold(tr[observed], te[observed],
                                             cfg = cfg, n_rbf = 5, seed = 17)
  stopifnot(identical(feasible$scores$DR, feasible_observed$scores$DR),
            !feasible$oracle_U, identical(names(feasible$scores), "DR"),
            all(c("OR", "IPW") %in% names(feasible$point_contributions)))
  targeted <- target_conventional_cv(feasible$components, te$Y)
  stopifnot(max(abs(targeted$diagnostics$weighted_residual_mean)) < 1e-10,
            max(abs(targeted$diagnostics$score_mean_minus_plugin)) < 1e-10,
            max(abs(colMeans(targeted$scores) - targeted$estimates)) < 1e-10,
            all(is.finite(targeted$scores)))
  tr$U <- tr$U + 1000
  te$U <- -te$U - 1000
  feasible_changed_u <- fit_conventional_fold(tr, te, cfg = cfg,
                                              n_rbf = 5, seed = 17)
  stopifnot(identical(feasible$scores$DR, feasible_changed_u$scores$DR))

  # An oracle fit must explicitly request U and require it in both datasets.
  oracle <- fit_conventional_fold(full[1:400, ], full[401:600, ], cfg = cfg,
                                  adjust = c("X", "Z", "W", "U"))
  stopifnot(oracle$oracle_U)
  missing_u <- try(fit_conventional_fold(full[1:400, observed],
                    full[401:600, observed], cfg = cfg,
                    adjust = c("X", "Z", "W", "U")), silent = TRUE)
  stopifnot(inherits(missing_u, "try-error"))

  # No hidden confounding and nonlinear outcome variants must remain runnable.
  cfg0 <- dgp_config(confounding = FALSE)
  d0 <- simulate_stochastic_dgp(600, cfg0, seed = 9231)
  r0 <- fit_conventional_fold(d0[1:400, ], d0[401:600, ], cfg = cfg0)
  cfg1 <- dgp_config(rho = 1)
  d1 <- simulate_stochastic_dgp(600, cfg1, seed = 9231)
  r1 <- fit_conventional_fold(d1[1:400, ], d1[401:600, ], cfg = cfg1,
                              n_rbf = 8, seed = 55)
  stopifnot(all(is.finite(r0$scores$DR)), all(is.finite(r1$scores$DR)),
            all(!r0$diagnostics$weights_clipped),
            all(!r1$diagnostics$weights_clipped))
  cat("Conventional estimator tests passed.\n")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) != 1L) stop("Run this file with Rscript.")
  run_conventional_tests(dirname(dirname(normalizePath(script))))
}
