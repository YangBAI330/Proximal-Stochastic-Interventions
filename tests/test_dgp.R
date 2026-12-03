# Independent structural, truth, and conditional bridge checks.
# No fitted-estimator coverage is used to select any simulation setting.
run_dgp_tests <- function(project_dir) {
  source(file.path(project_dir, "R", "dgp.R"), local = environment())
  close <- function(actual, expected, tolerance = 1e-9, label = "DGP identity") {
    discrepancy <- max(abs(actual - expected))
    if (!is.finite(discrepancy) || discrepancy > tolerance)
      stop(label, ": maximum error ", discrepancy, " exceeds ", tolerance)
  }
  # Independent standard-normal Gauss-Hermite quadrature from its Jacobi
  # matrix; no truth_stochastic_dgp()/normal_expectation() internals are used.
  gh_order <- 18L
  jacobi <- matrix(0, gh_order, gh_order)
  for (i in seq_len(gh_order - 1L)) {
    jacobi[i, i + 1L] <- jacobi[i + 1L, i] <- sqrt(i)
  }
  gh <- eigen(jacobi, symmetric = TRUE)
  nodes <- gh$values
  weights <- gh$vectors[1L, ]^2
  close(sum(weights), 1)
  close(sum(weights * nodes^2), 1)

  # Independently integrate X and the Gaussian law of (A,U) conditional on X,
  # plus an independent policy draw. M's Gaussian noise and W's measurement
  # noise are integrated analytically. This retains nonlinear A and X terms
  # in the structural mediator instead of imposing a Gaussian law on M.
  grid <- expand.grid(rep(list(seq_len(gh_order)), 4L))
  x <- nodes[grid[[1L]]]
  e1 <- nodes[grid[[2L]]]
  e2 <- nodes[grid[[3L]]]
  ep <- nodes[grid[[4L]]]
  grid_weights <- weights[grid[[1L]]] * weights[grid[[2L]]] *
    weights[grid[[3L]]] * weights[grid[[4L]]]
  population_quad <- function(cfg, delta) {
    xu <- if (is.null(cfg$xu)) 0 else cfg$xu
    m_sin_x <- if (is.null(cfg$m_sin_x)) 0 else cfg$m_sin_x
    m_sin_a <- if (is.null(cfg$m_sin_a)) 0 else cfg$m_sin_a
    latent_variance <- 1 - xu^2
    ax <- 0.5 + 0.3 * cfg$az
    bu <- cfg$au + cfg$az
    alpha <- ax + bu * xu
    va <- 1 + (cfg$az * cfg$tau_z)^2 + bu^2 * latent_variance
    a <- alpha * x + sqrt(va) * e1
    cau <- bu * latent_variance
    u <- xu * x + cau / sqrt(va) * e1 +
      sqrt(latent_variance - cau^2 / va) * e2
    mediator_mean <- function(aa) cfg$am * aa +
      cfg$rho * m_sin_a * sin(aa) + cfg$mu * u + 0.3 * x +
      cfg$rho * m_sin_x * sin(x)
    m <- mediator_mean(a)
    ad <- a + delta * policy_mean_fraction(x, cfg) +
      abs(cfg$noise_scale * delta) * ep
    md <- mediator_mean(ad)
    # E[sin(M)|A,U,X] = exp(-1/2) sin(E[M|A,U,X]).
    y <- function(aa, mm) 1 + 0.5 * aa + 0.8 * mm + cfg$yam * aa * mm +
      0.1 * aa^2 + cfg$yu * u + cfg$yu2 * (u^2 - 1) +
      0.2 * (0.3 * x + u) + 0.3 * x +
      cfg$rho * (0.3 * sin(aa) + 0.2 * exp(-0.5) * sin(mm) + cfg$yusin * sin(u))
    mu <- sum(grid_weights * y(a, m))
    theta <- sum(grid_weights * y(ad, m))
    psi <- sum(grid_weights * y(ad, md))
    c(mu = mu, theta = theta, psi = psi, PIIE = psi - theta,
      PIDE = theta - mu, PIE = psi - mu)
  }
  configurations <- expand.grid(yam = c(0, 0.2), rho = c(0, 1), am = c(0.15, 0.5),
    confounding = c(FALSE, TRUE), az = c(0, 0.3), xu = c(0, 0.5))
  configurations$m_sin_x <- 0.3
  configurations$m_sin_a <- 0.2
  # Also check the former nonlinear-Y-only case at both U-to-X settings.
  configurations <- rbind(configurations,
    data.frame(yam = 0.2, rho = 1, am = 0.15, confounding = TRUE,
               az = 0.3, xu = c(0, 0.5), m_sin_x = 0, m_sin_a = 0))
  for (i in seq_len(nrow(configurations))) {
    cfg <- do.call(dgp_config, as.list(configurations[i, ]))
    for (delta in c(-0.35, 0.5)) {
      close(population_quad(cfg, delta), truth_stochastic_dgp(delta, cfg),
            2e-8, "Independent population quadrature")
    }
    dat <- simulate_stochastic_dgp(6, cfg, seed = 8301,
                                    include_latent = TRUE)
    for (delta in c(0, -0.35, 0.5)) {
      # Row-level structural values and known-bridge policy integrals agree
      # with quadrature over actual stochastic treatment draws.
      structural <- structural_policy_values(dat, delta, cfg)
      kp <- policy_parameters(dat, delta, cfg)
      for (j in seq_len(nrow(dat))) {
        row <- dat[rep(j, gh_order), , drop = FALSE]
        ad <- kp$mean[j] + kp$sd * nodes
        md <- row$M + cfg$am * (ad - row$A) +
          cfg$rho * cfg$m_sin_a * (sin(ad) - sin(row$A))
        yt <- outcome_structural(ad, row$M, row$U, row$W, row$X,
                                  row$eps_Y, cfg)
        yp <- outcome_structural(ad, md, row$U, row$W, row$X,
                                  row$eps_Y, cfg)
        close(structural[j, c("theta", "psi")],
              c(sum(weights * yt), sum(weights * yp)), 1e-10,
              "Individual structural policy integration")
        for (target in c("psi", "theta")) {
          close(oracle_policy_outcome_bridge(dat[j, ], delta, target, cfg),
                sum(weights * oracle_outcome_bridge(row, target, ad, cfg)),
                1e-10, "Known outcome bridge policy integral")
        }
      }
      if (delta == 0)
        close(structural[, c("PIIE", "PIDE", "PIE")], 0, 1e-12)
    }

    # Stronger-than-observed conditional outcome bridge equations: integrate
    # W|U,X at fixed (U,A,X), retaining fixed M for theta and integrating M
    # for psi. This checks the proxy deconvolution formulas at each point.
    for (j in seq_len(nrow(dat))) {
      row <- dat[rep(j, gh_order), , drop = FALSE]
      w_mean <- 0.3 * row$X + row$U
      row$W <- w_mean + cfg$tau_w * nodes
      natural_m <- cfg$am * row$A + cfg$mu * row$U + 0.3 * row$X +
        cfg$rho * (cfg$m_sin_x * sin(row$X) + cfg$m_sin_a * sin(row$A)) + nodes
      expected_psi_y <- sum(weights * outcome_structural(row$A, natural_m,
        row$U, w_mean, row$X, cfg = cfg))
      expected_theta_y <- outcome_structural(dat$A[j], dat$M[j], dat$U[j],
        0.3 * dat$X[j] + dat$U[j], dat$X[j], cfg = cfg)
      close(sum(weights * oracle_outcome_bridge(row, "psi", cfg = cfg)),
            expected_psi_y, 1e-10, "Conditional psi outcome bridge")
      close(sum(weights * oracle_outcome_bridge(row, "theta", cfg = cfg)),
            expected_theta_y, 1e-10, "Conditional theta outcome bridge")

      # Integrate Z|U,A,X (also conditional on M for theta). Direct Z->A
      # makes the old Z|U,X distribution incorrect for this bridge equation.
      # These conditional formulas are derived directly from independent
      # structural errors, without using the production bridge helper.
      ax <- 0.5 + 0.3 * cfg$az
      bu <- cfg$au + cfg$az
      ve <- 1 + (cfg$az * cfg$tau_z)^2
      z_mean <- 0.3 * row$X + row$U + cfg$az * cfg$tau_z^2 / ve *
        (row$A - ax * row$X - bu * row$U)
      row$Z <- z_mean + cfg$tau_z / sqrt(ve) * nodes
      for (target in c("psi", "theta")) {
        for (delta in c(-0.35, 0.5)) {
          kp <- policy_parameters(dat[j, ], delta, cfg)
          # Bayes normalization of A|U,M,X cancels in the joint-density
          # ratio. A|U,M,X is not Gaussian when M contains sin(A).
          a0 <- dat$A[j] - kp$shift + kp$sd * nodes
          natural_a_mean <- ax * dat$X[j] + bu * dat$U[j]
          ratio_values <- dnorm(a0, natural_a_mean, sqrt(ve)) /
            dnorm(dat$A[j], natural_a_mean, sqrt(ve))
          if (target == "theta") {
            m_mean <- function(aa) cfg$am * aa + cfg$rho * cfg$m_sin_a * sin(aa) +
              cfg$mu * dat$U[j] + 0.3 * dat$X[j] +
              cfg$rho * cfg$m_sin_x * sin(dat$X[j])
            ratio_values <- ratio_values * dnorm(dat$M[j], m_mean(a0), 1) /
              dnorm(dat$M[j], m_mean(dat$A[j]), 1)
          }
          ratio <- sum(weights * ratio_values)
          close(sum(weights * oracle_treatment_bridge(row, delta, target, cfg)),
                ratio, 1e-10, "Conditional treatment bridge density ratio")
        }
      }
    }
  }
  # A randomized policy integration check uses a fixed seed and a sampling-
  # uncertainty tolerance, supplementing the deterministic checks above.
  cfg <- dgp_config(yam = 0.2, rho = 1)
  dat <- simulate_stochastic_dgp(50000L, cfg, seed = 73119, include_latent = TRUE)
  ad <- draw_policy_treatment(dat, -0.35, cfg, seed = 17111)
  md <- dat$M + cfg$am * (ad - dat$A) +
    cfg$rho * cfg$m_sin_a * (sin(ad) - sin(dat$A))
  random_values <- cbind(
    theta = outcome_structural(ad, dat$M, dat$U, dat$W, dat$X, dat$eps_Y, cfg),
    psi = outcome_structural(ad, md, dat$U, dat$W, dat$X, dat$eps_Y, cfg))
  residual <- random_values - structural_policy_values(dat, -0.35, cfg)[,
    c("theta", "psi"), drop = FALSE]
  stopifnot(all(abs(colMeans(residual)) < 6 * apply(residual, 2L, sd) / sqrt(nrow(dat))))
  # Paired simulations use the same exogenous errors: the new direct arrow
  # must have its stated structural coefficient, rather than a covariance-only change.
  old_edge <- simulate_stochastic_dgp(1000L, dgp_config(az = 0), seed = 3181L)
  new_edge <- simulate_stochastic_dgp(1000L, dgp_config(az = 0.3), seed = 3181L)
  close(new_edge$A - old_edge$A, 0.3 * old_edge$Z, 1e-12, "Direct Z-to-A edge")
  independent_x <- simulate_stochastic_dgp(1000L, dgp_config(xu = 0),
    seed = 3819L, include_latent = TRUE)
  caused_x <- simulate_stochastic_dgp(1000L, dgp_config(xu = 0.5),
    seed = 3819L, include_latent = TRUE)
  close(caused_x$X, 0.5 * independent_x$U + sqrt(0.75) * independent_x$X,
    1e-12, "Direct U-to-X structural equation with shared exogenous draws")
  close(caused_x$eps_X, independent_x$eps_X, 0, "Shared X noise")
  close(caused_x$U, independent_x$U, 0, "Shared U draws")
  linear_cfg <- dgp_config(am = 0.15, yam = 0, rho = 0)
  nonlinear_cfg <- dgp_config(am = 0.15, yam = 0, rho = 1)
  linear <- simulate_stochastic_dgp(1000L, linear_cfg, seed = 2947L, include_latent = TRUE)
  nonlinear <- simulate_stochastic_dgp(1000L, nonlinear_cfg, seed = 2947L, include_latent = TRUE)
  close(nonlinear$M - linear$M, 0.3 * sin(linear$X) + 0.2 * sin(linear$A), 1e-12,
    "Nonlinear mediator sine-X and sine-A terms")
  base_y_at_nonlinear_m <- with(nonlinear,
    1 + 0.5 * A + 0.8 * M + 0.1 * A^2 + 0.5 * U +
      0.2 * (U^2 - 1) + 0.2 * W + 0.3 * X + eps_Y)
  close(nonlinear$Y - base_y_at_nonlinear_m,
    with(nonlinear, 0.3 * sin(A) + 0.2 * sin(M) + 0.2 * sin(U)),
    1e-12, "Nonlinear outcome sine terms")
  # Saved pre-revision configurations retain their original DGP semantics.
  legacy <- dgp_config(rho = 1, xu = 0, m_sin_x = 0, m_sin_a = 0)
  legacy$xu <- legacy$m_sin_x <- legacy$m_sin_a <- NULL
  explicit_legacy <- dgp_config(rho = 1, xu = 0, m_sin_x = 0, m_sin_a = 0)
  close(as.matrix(simulate_stochastic_dgp(100L, legacy, seed = 1938L)),
    as.matrix(simulate_stochastic_dgp(100L, explicit_legacy, seed = 1938L)),
    0, "Historical configuration generation")
  close(truth_stochastic_dgp(0.5, legacy), population_quad(explicit_legacy, 0.5),
    2e-8, "Historical configuration truth")
  close(outcome_structural(dat$A, dat$M, dat$U, dat$W + 1, dat$X, cfg = cfg) -
    outcome_structural(dat$A, dat$M, dat$U, dat$W, dat$X, cfg = cfg),
    0.2, 1e-12, "Direct W-to-Y edge")
  paired_scores <- oracle_scores(dat, -0.35, cfg) - structural_policy_values(dat, -0.35, cfg)
  stopifnot(all(abs(colMeans(paired_scores)) <
    6 * apply(paired_scores, 2L, sd) / sqrt(nrow(dat)) + 1e-12))
  # Independently simplified psi bridge variance is a useful guard against
  # silently retaining the pre-Z->A deconvolution after this DGP change.
  gp <- treatment_bridge_gaussian_parameters("psi", cfg)
  expected_V <- (1 + cfg$au^2 * cfg$tau_z^2) /
    (1 - cfg$az * cfg$au * cfg$tau_z^2)^2
  close(gp$V, expected_V, 1e-12, "New psi inverse bridge variance")
  # The configurable A*M coefficient has exactly its stated structural effect.
  close(outcome_structural(dat$A, dat$M, dat$U, dat$W, dat$X,
                           cfg = dgp_config(yam = 0.2)) -
          outcome_structural(dat$A, dat$M, dat$U, dat$W, dat$X,
                             cfg = dgp_config(yam = 0)), 0.2 * dat$A * dat$M, 1e-12)
  for (yam in c(0, 0.2)) {
    null <- dgp_config(yam = yam, am = 0, m_sin_a = 0, rho = 1)
    close(truth_stochastic_dgp(0.5, null)["PIIE"], 0, 1e-12)
    constant <- dgp_config(yam = yam, policy = "constant", p = 0.5)
    close(population_quad(constant, 0.5), truth_stochastic_dgp(0.5, constant), 1e-10)
  }
  stopifnot(abs(truth_stochastic_dgp(0.5,
    dgp_config(am = 0, m_sin_a = 0.2, rho = 1))["PIIE"]) > 1e-5)
  # Known nonlinear-A bridges use quadrature, so validate numerical accuracy
  # by doubling the order independently of the conditional equations above.
  nonlinear_cfg <- dgp_config(rho = 1)
  nonlinear_data <- simulate_stochastic_dgp(1000L, nonlinear_cfg, seed = 8451L)
  for (delta in c(-0.35, 0.5)) {
    for (target in c("psi", "theta")) {
      q32 <- oracle_treatment_bridge(nonlinear_data, delta, target, nonlinear_cfg, 32L)
      q64 <- oracle_treatment_bridge(nonlinear_data, delta, target, nonlinear_cfg, 64L)
      h32 <- oracle_policy_outcome_bridge(nonlinear_data, delta, target, nonlinear_cfg, 32L)
      h64 <- oracle_policy_outcome_bridge(nonlinear_data, delta, target, nonlinear_cfg, 64L)
      close((q32 - q64) / pmax(1, abs(q64)), 0, 5e-11,
        "Known treatment bridge quadrature convergence")
      close((h32 - h64) / pmax(1, abs(h64)), 0, 5e-11,
        "Known policy outcome bridge quadrature convergence")
    }
    close(population_mediator_sine(delta, nonlinear_cfg, quadrature_order = 32L),
      population_mediator_sine(delta, nonlinear_cfg, quadrature_order = 64L),
      5e-11, "Population mediator sine quadrature convergence")
  }
  close(oracle_treatment_bridge(nonlinear_data, 0, "theta", nonlinear_cfg),
    1, 0, "Identity policy nonlinear treatment bridge")
  cat("DGP tests passed: independent population and individual quadrature,",
      "conditional h/q bridge equations, U-to-X/Z-to-A/W-to-Y edges, nonlinear M and Y,",
      "historical configurations, yam=0/0.2, nonlinear/confounding",
      "settings, randomized policy integration, mediated null, and nonlinear bridge quadrature convergence.\n")
  invisible(TRUE)
}
