# DGP design for Proximal Inference for Stochastic Interventions
# Revised 2026-11-10. Dependencies: base R and stats only.
#
# Continuous stochastic intervention, specified by its conditional kernel:
#   K_delta(. | A, X) = Normal(A + delta * r(X), (noise_scale * delta)^2)
#   r(X) = plogis(0.5 * X), noise_scale = 0.4 by default.
# At delta=0 the kernel is the point mass at A. For delta != 0 and
# noise_scale > 0, A_delta retains positive conditional variance given A,X.
# cfg$policy selects the shape of r(X), not a Bernoulli probability law.
#
# This module generates data, calculates population truths, and evaluates
# KNOWN bridges. It does not fit PDML, tune bridges, or run published methods.
# The bridge and policy-integral formulas are checked independently against
# Gaussian quadrature and structural Monte Carlo moments in tests/test_dgp.R.
# Validate fitted-estimator coverage separately from these oracle checks.
#
# Main scenario:
#   cfg <- dgp_config(am = 0.15, yam = 0, az = 0.3)
#   dat <- simulate_stochastic_dgp(1000, cfg, seed = 1)
#   truth_stochastic_dgp(delta = 0.5, cfg = cfg)
#   oracle_score_summary(dat, delta = 0.5, cfg = cfg)
#
# Other scenarios:
#   nonlinear <- dgp_config(rho = 1)
#   weak_proxy <- dgp_config(tau_z = 1, tau_w = 1)
#   no_hidden_confounding <- dgp_config(confounding = FALSE)
#   mediated_null <- dgp_config(am = 0, m_sin_a = 0)
#   deterministic_mtp <- dgp_config(policy = "constant", p = 1, noise_scale = 0)
#   gaussian_constant_mean <- dgp_config(policy = "constant", p = 0.5)
#   a_delta <- draw_policy_treatment(dat, delta = 0.5, cfg = cfg, seed = 2)
#   policy_moment_diagnostics(delta = 0.5, cfg = cfg)
#
# The identity policy delta=0 is an algebra check, not a nondegenerate
# null-coverage experiment. Use am=m_sin_a=0 and delta>0 for a mediated null.
# Covariates and errors are Gaussian. Y and h have all polynomial moments;
# treatment-bridge moment conditions are checked explicitly below. Uniform
# boundedness of Y/h/q is not claimed.
# U and exogenous errors are returned ONLY when include_latent=TRUE.
# They must not be supplied to feasible estimators.

dgp_config <- function(tau_z = 0.5, tau_w = 0.5, rho = 0,
                       confounding = TRUE, am = 0.5,
                       policy = c("logistic", "constant"), p = 0.5,
                       noise_scale = 0.4, yam = 0.2, az = 0.3,
                       xu = 0.5, m_sin_x = 0.3, m_sin_a = 0.2) {
  policy <- match.arg(policy)
  stopifnot(length(tau_z) == 1L, is.finite(tau_z), tau_z > 0,
            length(tau_w) == 1L, is.finite(tau_w), tau_w > 0,
            length(rho) == 1L, is.finite(rho),
            is.logical(confounding), length(confounding) == 1L,
            !is.na(confounding), length(am) == 1L, is.finite(am),
            length(p) == 1L, is.finite(p), p >= 0, p <= 1,
            length(noise_scale) == 1L, is.finite(noise_scale), noise_scale >= 0,
            length(yam) == 1L, is.finite(yam),
            length(az) == 1L, is.finite(az),
            length(xu) == 1L, is.finite(xu), abs(xu) < 1,
            length(m_sin_x) == 1L, is.finite(m_sin_x),
            length(m_sin_a) == 1L, is.finite(m_sin_a))
  k <- as.numeric(confounding)
  list(tau_z = tau_z, tau_w = tau_w, rho = rho, am = am, az = az,
       xu = xu, m_sin_x = m_sin_x, m_sin_a = m_sin_a,
       design_version = "2026-11-10_U_to_X_nonlinear_A_and_X_in_M",
       au = 0.6 * k, mu = 0.5 * k, yu = 0.5 * k,
       yu2 = 0.2 * k, yusin = 0.2 * k,
       confounding = confounding, policy = policy, p = p,
       noise_scale = noise_scale, yam = yam)
}

# Missing fields represent the saved design before the 2026-11-10 revision.
dgp_xu <- function(cfg = dgp_config()) {
  if (is.null(cfg$xu)) 0 else cfg$xu
}

mediator_nonlinear_offset <- function(x, cfg = dgp_config()) {
  coefficient <- if (is.null(cfg$m_sin_x)) 0 else cfg$m_sin_x
  cfg$rho * coefficient * sin(x)
}

dgp_m_sin_a <- function(cfg = dgp_config()) {
  if (is.null(cfg$m_sin_a)) 0 else cfg$m_sin_a
}

mediator_treatment_mean <- function(a, cfg = dgp_config()) {
  cfg$am * a + cfg$rho * dgp_m_sin_a(cfg) * sin(a)
}

mediator_structural <- function(a, u, x, em = 0, cfg = dgp_config()) {
  mediator_treatment_mean(a, cfg) + cfg$mu * u + 0.3 * x +
    mediator_nonlinear_offset(x, cfg) + em
}

.dgp_quadrature_cache <- new.env(parent = emptyenv())
normal_quadrature <- function(order = 32L) {
  stopifnot(length(order) == 1L, is.finite(order), order >= 2L,
            order == as.integer(order))
  key <- as.character(order)
  if (!exists(key, envir = .dgp_quadrature_cache, inherits = FALSE)) {
    jacobi <- matrix(0, order, order)
    for (j in seq_len(order - 1L)) jacobi[j, j + 1L] <- jacobi[j + 1L, j] <- sqrt(j)
    ee <- eigen(jacobi, symmetric = TRUE)
    assign(key, list(nodes = ee$values, weights = ee$vectors[1L, ]^2),
           envir = .dgp_quadrature_cache)
  }
  get(key, envir = .dgp_quadrature_cache, inherits = FALSE)
}

# Reduced Gaussian coefficients implied by the structural edge Z -> A:
# A = ax*X + bu*U + az*tau_z*eps_Z + eps_A.
dgp_treatment_coefficients <- function(cfg = dgp_config()) {
  az <- if (is.null(cfg$az)) 0 else cfg$az # Historical configurations had az=0.
  c(ax = 0.5 + 0.3 * az, bu = cfg$au + az,
    ve = 1 + (az * cfg$tau_z)^2, az = az)
}

# Z and A are no longer independent given U,X. Residualizing Z against A
# gives Ztilde=U+eta, with eta independent of (U,A,M,X). The Gaussian inverse
# bridge then has the same form as before, but uses the corrected score S,V.
treatment_bridge_gaussian_parameters <- function(target = c("psi", "theta"),
                                                  cfg = dgp_config()) {
  target <- match.arg(target)
  co <- dgp_treatment_coefficients(cfg)
  ax <- unname(co["ax"]); bu <- unname(co["bu"]); ve <- unname(co["ve"])
  k <- unname(co["az"]) * cfg$tau_z^2 / ve
  loading <- 1 - k * bu
  if (abs(loading) < 1e-10)
    stop("Z supplies no residual information about U given A,X; the Gaussian treatment bridge is unidentified.")
  proxy_variance <- cfg$tau_z^2 / (ve * loading^2)
  if (target == "psi") {
    v <- ve; cm <- 0; cx <- ax; cu <- bu
  } else {
    v <- 1 / (1 / ve + cfg$am^2)
    cm <- v * cfg$am
    cx <- v * (ax / ve - 0.3 * cfg$am)
    cu <- v * (bu / ve - cfg$am * cfg$mu)
  }
  list(v = v, cm = cm, cx = cx, cu = cu, ax = ax, bu = bu, ve = ve,
    k = k, loading = loading, proxy_variance = proxy_variance,
    V = 1 / v + (cu / v)^2 * proxy_variance)
}

# The bounded multiplier r(X) determines the conditional mean of the shift.
policy_mean_fraction <- function(x, cfg = dgp_config()) {
  if (cfg$policy == "logistic") plogis(0.5 * x) else rep(cfg$p, length(x))
}

policy_parameters <- function(dat, delta = 0.5, cfg = dgp_config()) {
  stopifnot(length(delta) == 1L, is.finite(delta))
  shift <- delta * policy_mean_fraction(dat$X, cfg)
  list(mean = dat$A + shift, shift = shift,
       sd = abs(cfg$noise_scale * delta),
       variance = (cfg$noise_scale * delta)^2)
}

# Use for counterfactual data generation only. Score evaluation below
# integrates over K_delta analytically or by deterministic quadrature; it
# does not call this RNG helper.
draw_policy_treatment <- function(dat, delta = 0.5, cfg = dgp_config(),
                                  seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  kp <- policy_parameters(dat, delta, cfg)
  if (kp$sd == 0) return(kp$mean)
  rnorm(nrow(dat), mean = kp$mean, sd = kp$sd)
}

policy_kernel_density <- function(a_delta, dat, delta = 0.5,
                                   cfg = dgp_config(), log = FALSE) {
  kp <- policy_parameters(dat, delta, cfg)
  if (kp$sd == 0) {
    stop("This kernel is a point mass and has no Lebesgue density.")
  }
  dnorm(a_delta, mean = kp$mean, sd = kp$sd, log = log)
}

# For the Gaussian core, S_j has variance V_j and is independent of X.
# E[q_j^p] is finite when (p-1)*(noise_scale*delta)^2*V_j < 1.
# Bounded sin(A) in M changes log q by at most a linear-growth term in the
# Gaussian core state, so strict finite/infinite cases are unchanged. The
# equality boundary is uncertified for the nonlinear theta bridge.
policy_moment_diagnostics <- function(delta = 0.5, cfg = dgp_config()) {
  stopifnot(length(delta) == 1L, is.finite(delta))
  vs <- vapply(c("psi", "theta"), function(target)
    treatment_bridge_gaussian_parameters(target, cfg)$V, numeric(1))
  w <- (cfg$noise_scale * delta)^2 * vs
  nonlinear <- c(FALSE, cfg$rho * dgp_m_sin_a(cfg) != 0)
  finite_moment <- function(multiplier) {
    value <- multiplier * w
    answer <- value < 1
    answer[nonlinear & abs(value - 1) <= 1e-12] <- NA
    unname(answer)
  }
  data.frame(target = names(vs), V = unname(vs),
             variance_product = unname(w),
             moment_basis = ifelse(nonlinear,
               "Gaussian-core strict tails; bounded nonlinear perturbation",
               "Gaussian inverse bridge"),
             finite_second_moment = finite_moment(1),
             finite_fourth_moment = finite_moment(3), row.names = NULL)
}

outcome_structural <- function(a, m, u, w, x, ey = 0,
                               cfg = dgp_config()) {
  1 + 0.5 * a + 0.8 * m + cfg$yam * a * m + 0.1 * a^2 +
    cfg$yu * u + cfg$yu2 * (u^2 - 1) + 0.2 * w + 0.3 * x + ey +
    cfg$rho * (0.3 * sin(a) + 0.2 * sin(m) + cfg$yusin * sin(u))
}

simulate_stochastic_dgp <- function(n, cfg = dgp_config(), seed = NULL,
                                    include_latent = FALSE) {
  stopifnot(length(n) == 1L, is.finite(n), n >= 2, n == as.integer(n))
  if (!is.null(seed)) set.seed(seed)
  ex <- rnorm(n)
  u <- rnorm(n)
  xu <- dgp_xu(cfg)
  x <- xu * u + sqrt(1 - xu^2) * ex
  ez <- rnorm(n)
  ew <- rnorm(n)
  ea <- rnorm(n)
  em <- rnorm(n)
  ey <- rnorm(n)
  z <- 0.3 * x + u + cfg$tau_z * ez
  w <- 0.3 * x + u + cfg$tau_w * ew
  az <- unname(dgp_treatment_coefficients(cfg)["az"])
  a <- 0.5 * x + cfg$au * u + az * z + ea
  m <- mediator_structural(a, u, x, em, cfg)
  y <- outcome_structural(a, m, u, w, x, ey, cfg)
  ans <- data.frame(X = x, Z = z, W = w, A = a, M = m, Y = y)
  if (include_latent) {
    ans$U <- u
    ans$eps_X <- ex
    ans$eps_M <- em
    ans$eps_Y <- ey
  }
  ans
}

# Deterministic one-dimensional quadrature, not Monte Carlo truth.
normal_expectation <- function(fun) {
  integrate(function(x) fun(x) * dnorm(x), -Inf, Inf,
            rel.tol = 1e-10, abs.tol = 1e-11,
            subdivisions = 500L, stop.on.error = TRUE)$value
}

truth_stochastic_dgp <- function(delta = 0.5, cfg = dgp_config()) {
  stopifnot(length(delta) == 1L, is.finite(delta))
  if (cfg$policy == "constant") {
    pb <- cfg$p
    px <- 0
    p2 <- cfg$p^2
  } else {
    pb <- 0.5
    px <- normal_expectation(function(x) x * policy_mean_fraction(x, cfg))
    p2 <- normal_expectation(function(x) policy_mean_fraction(x, cfg)^2)
  }
  co <- dgp_treatment_coefficients(cfg)
  ax <- unname(co["ax"]); bu <- unname(co["bu"]); ve <- unname(co["ve"])
  xu <- dgp_xu(cfg)
  alpha <- ax + bu * xu
  latent_variance <- 1 - xu^2
  var_a_given_x <- ve + bu^2 * latent_variance
  var_a <- alpha^2 + var_a_given_x
  covariance_au <- ax * xu + bu
  xg <- normal_expectation(function(x) x * mediator_nonlinear_offset(x, cfg))
  ca <- cfg$rho * dgp_m_sin_a(cfg)
  cov_am <- cfg$am * var_a + ca * var_a * exp(-var_a / 2) +
    cfg$mu * covariance_au + 0.3 * alpha + alpha * xg
  mean_y <- 1 + cfg$yam * cov_am + 0.1 * var_a
  mx <- alpha * cfg$am + cfg$mu * xu + 0.3
  pg <- normal_expectation(function(x)
    policy_mean_fraction(x, cfg) * mediator_nonlinear_offset(x, cfg))
  psin <- if (ca != 0) exp(-var_a_given_x / 2) * normal_expectation(function(x)
    policy_mean_fraction(x, cfg) * sin(alpha * x)) else 0

  s2 <- (cfg$noise_scale * delta)^2
  shift_second_moment <- delta^2 * p2 + s2
  direct <- delta * (0.5 * pb + (cfg$yam * mx + 0.2 * alpha) * px +
    cfg$yam * (pg + ca * psin)) +
    0.1 * shift_second_moment
  indirect <- cfg$am * (delta * (0.8 * pb + alpha * cfg$yam * px) +
    cfg$yam * shift_second_moment)

  if (cfg$rho != 0) {
    var_m_given_x <- cfg$am^2 * ve +
      (cfg$am * bu + cfg$mu)^2 * latent_variance + 1
    da <- normal_expectation(function(x) {
      d <- delta * policy_mean_fraction(x, cfg)
      exp(-(var_a_given_x + s2) / 2) * sin(alpha * x + d) -
        exp(-var_a_given_x / 2) * sin(alpha * x)
    })
    dm <- if (ca == 0) normal_expectation(function(x) {
        d <- delta * policy_mean_fraction(x, cfg)
        phase <- mx * x + mediator_nonlinear_offset(x, cfg)
        exp(-(var_m_given_x + cfg$am^2 * s2) / 2) *
          sin(phase + cfg$am * d) - exp(-var_m_given_x / 2) * sin(phase)
      }) else population_mediator_sine(delta, cfg)
    if (ca != 0) {
      ad_sinad <- normal_expectation(function(x) {
        m <- alpha * x + delta * policy_mean_fraction(x, cfg)
        v <- var_a_given_x + s2
        exp(-v / 2) * (m * sin(m) + v * cos(m))
      })
      indirect <- indirect + ca * (0.8 * da + cfg$yam *
        (ad_sinad - var_a * exp(-var_a / 2) - delta * psin))
    }
    direct <- direct + cfg$rho * 0.3 * da
    indirect <- indirect + cfg$rho * 0.2 * dm
  }

  c(mu = mean_y, theta = mean_y + direct,
    psi = mean_y + direct + indirect,
    PIIE = indirect, PIDE = direct, PIE = direct + indirect)
}

# Integrate U and the mediator error analytically, then A_delta by Gaussian
# quadrature and X by adaptive quadrature. This is a structural causal mean,
# with no fitted quantities and no simulation noise. The covariance argument
# also permits the independent-redraw DH policy's structural distribution.
population_mediator_sine <- function(delta = 0.5, cfg = dgp_config(),
                                     cov_au = NULL, quadrature_order = 32L) {
  co <- dgp_treatment_coefficients(cfg)
  xu <- dgp_xu(cfg); latent_variance <- 1 - xu^2
  alpha <- unname(co["ax"] + co["bu"] * xu)
  va <- unname(co["ve"] + co["bu"]^2 * latent_variance)
  vstar <- va + (cfg$noise_scale * delta)^2
  if (is.null(cov_au)) cov_au <- unname(co["bu"] * latent_variance)
  conditional_u_variance <- latent_variance - cov_au^2 / vstar
  if (conditional_u_variance < -1e-12) stop("Invalid structural A/U covariance.")
  gh <- normal_quadrature(quadrature_order)
  normal_expectation(function(x) {
    mstar <- alpha * x + delta * policy_mean_fraction(x, cfg)
    result <- rep(0, length(x))
    for (j in seq_along(gh$nodes)) {
      a <- mstar + sqrt(vstar) * gh$nodes[j]
      ubar <- xu * x + cov_au / vstar * (a - mstar)
      phase <- mediator_structural(a, ubar, x, cfg = cfg)
      result <- result + gh$weights[j] * sin(phase)
    }
    exp(-0.5 * (1 + cfg$mu^2 * max(0, conditional_u_variance))) * result
  })
}

# These are known, DGP-specific bridges for validation only.
oracle_outcome_bridge <- function(dat, target = c("psi", "theta"),
                                  a = dat$A, cfg = dgp_config()) {
  target <- match.arg(target)
  u1 <- dat$W - 0.3 * dat$X
  u2 <- u1^2 - cfg$tau_w^2
  common <- 1 + 0.5 * a + 0.1 * a^2 + cfg$yu * u1 +
    cfg$yu2 * (u2 - 1) + 0.2 * dat$W + 0.3 * dat$X
  if (target == "theta") {
    out <- common + (0.8 + cfg$yam * a) * dat$M
    sm <- sin(dat$M)
  } else {
    mbar <- mediator_structural(a, u1, dat$X, cfg = cfg)
    out <- common + (0.8 + cfg$yam * a) * mbar
    sm <- exp(-0.5 + 0.5 * cfg$mu^2 * cfg$tau_w^2) * sin(mbar)
  }
  out + cfg$rho * (0.3 * sin(a) + 0.2 * sm +
    cfg$yusin * exp(cfg$tau_w^2 / 2) * sin(u1))
}

# Gaussian policy integral: analytic for the primary scenario, deterministic
# Gauss-Hermite quadrature for the nonlinear treatment-mediator component.
oracle_policy_outcome_bridge <- function(dat, delta = 0.5,
                                         target = c("psi", "theta"),
                                         cfg = dgp_config(), quadrature_order = 32L) {
  target <- match.arg(target)
  kp <- policy_parameters(dat, delta, cfg)
  a_star <- kp$mean
  s2 <- kp$variance
  if (target == "psi" && cfg$rho * dgp_m_sin_a(cfg) != 0 && s2 > 0) {
    gh <- normal_quadrature(quadrature_order)
    result <- rep(0, nrow(dat))
    for (j in seq_along(gh$nodes)) result <- result + gh$weights[j] *
      oracle_outcome_bridge(dat, target, a_star + sqrt(s2) * gh$nodes[j], cfg)
    return(result)
  }
  ans <- oracle_outcome_bridge(dat, target, a = a_star, cfg = cfg)
  ans <- ans + 0.1 * s2 +
    cfg$rho * 0.3 * expm1(-s2 / 2) * sin(a_star)
  if (target == "psi") {
    u1 <- dat$W - 0.3 * dat$X
    mbar <- mediator_structural(a_star, u1, dat$X, cfg = cfg)
    ans <- ans + cfg$yam * cfg$am * s2 +
      cfg$rho * 0.2 * exp(-0.5 + 0.5 * cfg$mu^2 * cfg$tau_w^2) *
        expm1(-cfg$am^2 * s2 / 2) * sin(mbar)
  }
  ans
}

oracle_treatment_bridge <- function(dat, delta = 0.5,
                                    target = c("psi", "theta"),
                                    cfg = dgp_config(), quadrature_order = 32L) {
  target <- match.arg(target)
  gp <- treatment_bridge_gaussian_parameters(target, cfg)
  ztilde <- (dat$Z - 0.3 * dat$X - gp$k * (dat$A - gp$ax * dat$X)) / gp$loading
  kp <- policy_parameters(dat, delta, cfg)
  if (target == "theta" && cfg$rho * dgp_m_sin_a(cfg) != 0) {
    if (delta == 0) return(rep(1, nrow(dat)))
    gh <- if (kp$sd > 0) normal_quadrature(quadrature_order) else
      list(nodes = 0, weights = 1)
    ta <- mediator_treatment_mean(dat$A, cfg)
    mcenter <- dat$M - 0.3 * dat$X - mediator_nonlinear_offset(dat$X, cfg)
    terms <- vapply(seq_along(gh$nodes), function(j) {
      a0 <- dat$A - kp$shift + kp$sd * gh$nodes[j]
      da <- a0 - dat$A
      t0 <- mediator_treatment_mean(a0, cfg)
      dt <- t0 - ta
      C <- -da * (a0 + dat$A - 2 * gp$ax * dat$X) / (2 * gp$ve) +
        0.5 * dt * (2 * mcenter - t0 - ta)
      B <- gp$bu * da / gp$ve - cfg$mu * dt
      C + B * ztilde - 0.5 * B^2 * gp$proxy_variance + log(gh$weights[j])
    }, numeric(nrow(dat)))
    terms <- matrix(terms, nrow = nrow(dat))
    largest <- apply(terms, 1L, max)
    return(exp(largest + log(rowSums(exp(terms - largest)))))
  }
  mediator_core <- dat$M - mediator_nonlinear_offset(dat$X, cfg)
  s <- (dat$A - gp$cm * mediator_core - gp$cx * dat$X - gp$cu * ztilde) / gp$v
  vs <- gp$V
  den <- 1 + kp$variance * vs
  exp(-0.5 * log(den) +
    (kp$variance * s^2 + 2 * kp$shift * s - kp$shift^2 * vs) / (2 * den))
}

oracle_scores <- function(dat, delta = 0.5, cfg = dgp_config()) {
  moments <- policy_moment_diagnostics(delta, cfg)
  if (!isTRUE(all(moments$finite_second_moment))) {
    stop("The treatment bridge is outside L2 or its boundary moment is uncertified.")
  }
  get_score <- function(target) {
    h <- oracle_outcome_bridge(dat, target, cfg = cfg)
    kh <- oracle_policy_outcome_bridge(dat, delta, target, cfg)
    q <- oracle_treatment_bridge(dat, delta, target, cfg)
    kh + q * (dat$Y - h)
  }
  ps <- get_score("psi")
  th <- get_score("theta")
  cbind(mu = dat$Y, theta = th, psi = ps,
        PIIE = ps - th, PIDE = th - dat$Y, PIE = ps - dat$Y)
}

# Same covariance principle is required for fitted, out-of-fold PDML scores.
# In particular, compute sd(phi_psi - phi_theta), not independent mean SEs.
oracle_score_summary <- function(dat, delta = 0.5, cfg = dgp_config()) {
  scores <- oracle_scores(dat, delta, cfg)
  est <- colMeans(scores)
  se <- apply(scores, 2L, sd) / sqrt(nrow(scores))
  truth <- truth_stochastic_dgp(delta, cfg)[names(est)]
  lo <- est - qnorm(0.975) * se
  hi <- est + qnorm(0.975) * se
  data.frame(target = names(est), truth = unname(truth),
             estimate = unname(est), se = unname(se),
             lower = unname(lo), upper = unname(hi),
             covered = unname(lo <= truth & truth <= hi), row.names = NULL)
}

# Independent structural check; integrates the policy draw analytically or
# by Gaussian quadrature, retaining each person's latent counterfactual errors.
structural_policy_values <- function(dat, delta = 0.5, cfg = dgp_config()) {
  if (!all(c("U", "eps_M", "eps_Y") %in% names(dat))) {
    stop("Use include_latent=TRUE only for structural/oracle checks.")
  }
  kp <- policy_parameters(dat, delta, cfg)
  ad <- kp$mean
  md <- dat$M + cfg$am * kp$shift
  s2 <- kp$variance
  if (cfg$rho * dgp_m_sin_a(cfg) != 0) {
    gh <- if (kp$sd > 0) normal_quadrature() else list(nodes = 0, weights = 1)
    theta <- psi <- rep(0, nrow(dat))
    for (j in seq_along(gh$nodes)) {
      aa <- ad + kp$sd * gh$nodes[j]
      mm <- mediator_structural(aa, dat$U, dat$X, dat$eps_M, cfg)
      theta <- theta + gh$weights[j] *
        outcome_structural(aa, dat$M, dat$U, dat$W, dat$X, dat$eps_Y, cfg)
      psi <- psi + gh$weights[j] *
        outcome_structural(aa, mm, dat$U, dat$W, dat$X, dat$eps_Y, cfg)
    }
    return(cbind(mu = dat$Y, theta = theta, psi = psi,
      PIIE = psi - theta, PIDE = theta - dat$Y, PIE = psi - dat$Y))
  }
  yt <- outcome_structural(ad, dat$M, dat$U, dat$W, dat$X, dat$eps_Y, cfg)
  yp <- outcome_structural(ad, md, dat$U, dat$W, dat$X, dat$eps_Y, cfg)
  sine_a_correction <- cfg$rho * 0.3 * expm1(-s2 / 2) * sin(ad)
  theta <- yt + 0.1 * s2 + sine_a_correction
  psi <- yp + (0.1 + cfg$yam * cfg$am) * s2 + sine_a_correction +
    cfg$rho * 0.2 * expm1(-cfg$am^2 * s2 / 2) * sin(md)
  cbind(mu = dat$Y, theta = theta, psi = psi,
        PIIE = psi - theta, PIDE = theta - dat$Y, PIE = psi - dat$Y)
}

# A small oracle study. It does not estimate bridge functions and therefore
# does not establish the empirical coverage or runtime of fitted PDML.
run_oracle_diagnostic <- function(n = 1000, reps = 1000, delta = 0.5,
                                  cfg = dgp_config(), seed = 20261104) {
  stopifnot(length(reps) == 1L, reps >= 2, reps == as.integer(reps))
  set.seed(seed)
  target_names <- names(truth_stochastic_dgp(delta, cfg))
  est <- se <- matrix(NA_real_, reps, length(target_names),
                     dimnames = list(NULL, target_names))
  truth <- truth_stochastic_dgp(delta, cfg)
  elapsed <- system.time({
    for (r in seq_len(reps)) {
      dat <- simulate_stochastic_dgp(n, cfg)
      scores <- oracle_scores(dat, delta, cfg)
      est[r, ] <- colMeans(scores)
      se[r, ] <- apply(scores, 2L, sd) / sqrt(n)
    }
  })[["elapsed"]]
  err <- sweep(est, 2L, truth, "-")
  covered <- abs(err) <= qnorm(0.975) * se
  coverage <- colMeans(covered)
  tab <- data.frame(target = target_names, truth = unname(truth),
    bias = colMeans(err), rmse = sqrt(colMeans(err^2)),
    empirical_sd = apply(est, 2L, sd), mean_se = colMeans(se),
    coverage = coverage, coverage_mcse = sqrt(coverage * (1 - coverage) / reps),
    mean_ci_length = 2 * qnorm(0.975) * colMeans(se), row.names = NULL)
  list(summary = tab, estimates = est, standard_errors = se,
       elapsed_seconds = elapsed, n = n, reps = reps, delta = delta,
       cfg = cfg, seed = seed, policy_moments = policy_moment_diagnostics(delta, cfg),
       type = "Known-bridge oracle diagnostic only")
}

# Reference checks for the historical az=0 coefficients:
# truth_stochastic_dgp(0.5, dgp_config(az=0, xu=0, m_sin_x=0)):
#   mu    = 1.412000000000
#   theta = 1.559991221617
#   psi   = 1.673540666337
#   PIIE  = 0.113549444720
#   PIDE  = 0.147991221617
#   PIE   = 0.261540666337
# For policy='constant', p=.5, noise_scale=.4, delta=.5:
#   PIIE=.11025; PIDE=.13525; PIE=.2455.
# For am=m_sin_a=0, PIIE=0 for every delta and rho.
# For delta=0, theta=psi=mu and all effect scores are zero.
# The coverage values from the earlier Bernoulli-mixture kernel do not apply
# to this Gaussian kernel. Run a new oracle/fitted-estimator study.
