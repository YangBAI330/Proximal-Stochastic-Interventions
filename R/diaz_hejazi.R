# Diaz and Hejazi (2020), Causal mediation analysis for stochastic interventions.
# DOI: 10.1111/rssb.12362; https://arxiv.org/html/1901.02776
#
# This implements their one-step EIF (Theorem 2 and Lemma 1), averaged over
# the independent Gaussian random shift in this project's policy kernel.
# With noise_scale=0 it is their unbounded additive modified-treatment policy.
# With noise_scale>0 it is a randomized-shift extension of the same formula,
# not a call to the medshift package or an unchanged package implementation.
#
# IMPORTANT TARGET DISTINCTION:
# theta_DH = E_L integral m(a,m,L) g_delta(a|L) p(m|L) da dm.
# The repository's coupled theta instead retains the joint dependence between
# natural A and M. These are different when the outcome has an A*M interaction.
# The dh_aligned scenario (yam=0, rho=0) makes all three causal contrasts agree.
# Elsewhere use truth_diaz_hejazi(), NEVER the coupled truth for DH coverage.
#
# The theta score contains ALL three uncentered EIF terms:
#   g_delta(A|L)/e(A|M,L) * (Y-m) + b_delta(M,L)
#       + phi_delta(A,L) - c_delta(L).
# Here b_delta integrates A under g_delta; phi_delta integrates M|L and the
# shift kernel given natural A; c_delta integrates both A and M independently
# given L. The last two terms account for estimation of g(A|L).

# Expectations of a feature vector under conditionally INDEPENDENT Gaussian
# coordinates. Unspecified coordinates retain their observed values. Polynomial
# and Gaussian-section integrals are exact; standardize_features applies the
# feature map's fitted normalization/Nystrom transform only AFTER integration.
dh_expected_features <- function(map, dat, means = list(), variances = list()) {
  if (!setequal(names(means), names(variances)) ||
      !all(names(means) %in% map$vars)) {
    stop("Gaussian feature means and variances need matching feature names.")
  }
  z <- feature_input(map, dat)
  n <- nrow(z)
  moments <- vector("list", length(map$vars))
  variance_z <- matrix(0, n, length(map$vars))
  for (k in seq_along(map$vars)) {
    variable <- map$vars[k]
    if (variable %in% names(means)) {
      mean_k <- means[[variable]]
      variance_k <- variances[[variable]]
      if (!(length(mean_k) %in% c(1L, n)) ||
          !(length(variance_k) %in% c(1L, n)) ||
          any(!is.finite(c(mean_k, variance_k))) || any(variance_k < 0)) {
        stop("Invalid Gaussian feature integration parameters for ", variable, ".")
      }
      z[, k] <- (mean_k - map$input_center[k]) / map$input_scale[k]
      variance_z[, k] <- variance_k / map$input_scale[k]^2
    }
    mk <- vector("list", map$degree + 1L)
    mk[[1L]] <- rep(1, n)
    mk[[2L]] <- z[, k]
    if (map$degree >= 2L) for (power in 2:map$degree) {
      mk[[power + 1L]] <- z[, k] * mk[[power]] +
        (power - 1L) * variance_z[, k] * mk[[power - 1L]]
    }
    moments[[k]] <- mk
  }
  polynomial <- matrix(1, n, nrow(map$exponents))
  for (j in seq_len(nrow(map$exponents))) {
    for (k in which(map$exponents[j, ] > 0L)) {
      polynomial[, j] <- polynomial[, j] *
        moments[[k]][[map$exponents[j, k] + 1L]]
    }
  }
  if (!map$n_rbf) return(standardize_features(map, polynomial))
  log_rbf <- matrix(0, n, map$n_rbf)
  b2 <- map$bandwidth^2
  for (k in seq_along(map$vars)) {
    denominator <- b2 + variance_z[, k]
    differences <- outer(z[, k], map$centers[, k], "-")
    log_rbf <- log_rbf - 0.5 * log(denominator / b2) -
      differences^2 / (2 * denominator)
  }
  standardize_features(map, cbind(polynomial, exp(log_rbf)))
}

dh_normal_fit <- function(train, test, response, covariates, nonlinear_x = FALSE,
                           nonlinear_a = FALSE) {
  design <- cbind(`(Intercept)` = 1, as.matrix(train[covariates]))
  predicted <- cbind(`(Intercept)` = 1, as.matrix(test[covariates]))
  # The same estimated sine coefficient is available to feasible and oracle
  # comparators. No structural coefficient or latent U is supplied to this fit.
  if (isTRUE(nonlinear_x)) {
    if (!"X" %in% covariates) stop("The nonlinear Gaussian mean basis requires X.")
    design <- cbind(design, sin_X = sin(train$X))
    predicted <- cbind(predicted, sin_X = sin(test$X))
  }
  if (isTRUE(nonlinear_a)) {
    if (!"A" %in% covariates) stop("The nonlinear Gaussian mean basis requires A.")
    design <- cbind(design, sin_A = sin(train$A))
    predicted <- cbind(predicted, sin_A = sin(test$A))
  }
  fit <- stats::lm.fit(design, train[[response]])
  if (fit$rank != ncol(design) || any(!is.finite(fit$coefficients))) {
    stop("Rank deficient Diaz-Hejazi Gaussian regression: ", response, ".")
  }
  dof <- nrow(design) - fit$rank
  if (dof < 2L) stop("Insufficient residual degrees of freedom.")
  variance <- sum(fit$residuals^2) / dof
  if (!is.finite(variance) || variance <= 0) stop("Invalid Gaussian variance.")
  list(mean = drop(predicted %*% fit$coefficients), variance = variance,
       coefficients = fit$coefficients)
}

# M|A,L has a Gaussian residual, but M|L is a continuous Gaussian mixture
# when its mean contains sin(A). Integrate over the fitted A|L distribution;
# all coefficients below are estimated using the outer training data.
dh_mediator_mixture <- function(train, test, adjust, treatment,
                                 nonlinear_x = FALSE, order = 32L) {
  conditional <- dh_normal_fit(train, test, "M", c("A", adjust),
                                nonlinear_x, nonlinear_a = TRUE)
  quadrature <- normal_quadrature(order)
  a_nodes <- outer(treatment$mean, rep(1, length(quadrature$nodes))) +
    matrix(rep(sqrt(treatment$variance) * quadrature$nodes, each = nrow(test)),
           nrow(test))
  base <- conditional$mean - conditional$coefficients["A"] * test$A -
    conditional$coefficients["sin_A"] * sin(test$A)
  means <- base + conditional$coefficients["A"] * a_nodes +
    conditional$coefficients["sin_A"] * sin(a_nodes)
  log_components <- dnorm(test$M, means, sqrt(conditional$variance), log = TRUE)
  log_components <- sweep(log_components, 2L, log(quadrature$weights), "+")
  maximum <- apply(log_components, 1L, max)
  log_density <- maximum + log(rowSums(exp(log_components - maximum)))
  log_conditional <- dnorm(test$M, conditional$mean,
                            sqrt(conditional$variance), log = TRUE)
  list(means = means, variance = conditional$variance,
       weights = quadrature$weights, log_density = log_density,
       log_conditional = log_conditional, coefficients = conditional$coefficients,
       quadrature_order = length(quadrature$nodes))
}

dh_mixture_expected_features <- function(map, dat, a_mean, a_variance, mixture) {
  # A is independently redrawn from M|L. Average M's moments and Gaussian
  # kernel factor first, so fixed-coordinate and polynomial work is not
  # repeated for every quadrature node.
  z <- feature_input(map, dat)
  n <- nrow(dat)
  a_col <- match("A", map$vars)
  m_col <- match("M", map$vars)
  if (anyNA(c(a_col, m_col))) stop("Mixture feature integration requires A and M.")
  ma <- rep_len((a_mean - map$input_center[a_col]) / map$input_scale[a_col], n)
  va <- rep_len(a_variance / map$input_scale[a_col]^2, n)
  mm <- (mixture$means - map$input_center[m_col]) / map$input_scale[m_col]
  vm <- mixture$variance / map$input_scale[m_col]^2
  moments <- lapply(seq_along(map$vars), function(k) {
    if (k == m_col) {
      component <- vector("list", map$degree + 1L)
      component[[1L]] <- matrix(1, nrow(mm), ncol(mm))
      if (map$degree >= 1L) component[[2L]] <- mm
      if (map$degree >= 2L) for (power in 2:map$degree)
        component[[power + 1L]] <- mm * component[[power]] +
          (power - 1L) * vm * component[[power - 1L]]
      lapply(component, function(value) drop(value %*% mixture$weights))
    } else {
      mean <- if (k == a_col) ma else z[, k]
      variance <- if (k == a_col) va else 0
      coordinate <- vector("list", map$degree + 1L)
      coordinate[[1L]] <- rep(1, n)
      if (map$degree >= 1L) coordinate[[2L]] <- mean
      if (map$degree >= 2L) for (power in 2:map$degree)
        coordinate[[power + 1L]] <- mean * coordinate[[power]] +
          (power - 1L) * variance * coordinate[[power - 1L]]
      coordinate
    }
  })
  polynomial <- matrix(1, n, nrow(map$exponents))
  for (j in seq_len(nrow(map$exponents))) {
    for (k in which(map$exponents[j, ] > 0L))
      polynomial[, j] <- polynomial[, j] * moments[[k]][[map$exponents[j, k] + 1L]]
  }
  if (!map$n_rbf) return(standardize_features(map, polynomial))
  b2 <- map$bandwidth^2
  log_rbf <- matrix(0, n, map$n_rbf)
  for (k in setdiff(seq_along(map$vars), m_col)) {
    mean <- if (k == a_col) ma else z[, k]
    variance <- if (k == a_col) va else 0
    denominator <- b2 + variance
    log_rbf <- log_rbf - .5 * log(denominator / b2) -
      .5 * outer(mean, map$centers[, k], "-")^2 / denominator
  }
  mediator_factor <- matrix(0, n, map$n_rbf)
  for (j in seq_along(mixture$weights)) {
    mediator_factor <- mediator_factor + mixture$weights[j] *
      exp(-.5 * outer(mm[, j], map$centers[, m_col], "-")^2 / (b2 + vm))
  }
  mediator_factor <- sqrt(b2 / (b2 + vm)) * mediator_factor
  standardize_features(map, cbind(polynomial, exp(log_rbf) * mediator_factor))
}

fit_diaz_hejazi_fold <- function(train, test, delta = 0.5,
                                 cfg = dgp_config(),
                                 adjust = c("X", "Z", "W"),
                                 degree = 2L, n_rbf = 0L,
                                 bandwidth = 1.5,
                                 outcome_ridge = 1e-6, seed = NULL,
                                 quadrature_order = 32L) {
  adjust <- conventional_check_data(train, test, adjust)
  nonlinear_x <- !is.null(cfg$m_sin_x) && cfg$rho * cfg$m_sin_x != 0
  nonlinear_a <- cfg$rho * dgp_m_sin_a(cfg) != 0
  g <- dh_normal_fit(train, test, "A", adjust)
  if (nonlinear_a) {
    mediator <- dh_mediator_mixture(train, test, adjust, g, nonlinear_x,
                                     quadrature_order)
    log_e <- dnorm(test$A, g$mean, sqrt(g$variance), log = TRUE) +
      mediator$log_conditional - mediator$log_density
  } else {
    e <- dh_normal_fit(train, test, "A", c("M", adjust), nonlinear_x)
    mediator <- dh_normal_fit(train, test, "M", adjust, nonlinear_x)
    log_e <- dnorm(test$A, e$mean, sqrt(e$variance), log = TRUE)
  }
  kp <- policy_parameters(test, delta, cfg)
  intervention_mean <- g$mean + kp$shift
  intervention_variance <- g$variance + kp$variance
  log_g_delta <- dnorm(test$A, intervention_mean,
                       sqrt(intervention_variance), log = TRUE)

  fit_outcome <- function(target, offset) {
    vars <- unique(c("A", if (target == "theta") "M", adjust))
    feature_seed <- if (is.null(seed)) NULL else as.integer(seed + offset)
    # Match the ordinary conventional estimators' outcome learner. Only the
    # proximal minimax procedure uses the default Nystrom bridge RKHS.
    map <- fit_feature_map(train, vars, degree, n_rbf, bandwidth, feature_seed,
                            kernel = "feature")
    fit <- conventional_ridge_fit(eval_features(map, train), train$Y,
                                   outcome_ridge)
    observed <- drop(eval_features(map, test) %*% fit$coef)
    if (target == "psi") {
      ratio_log <- log_g_delta - dnorm(test$A, g$mean, sqrt(g$variance), log = TRUE)
      policy_mean <- drop(policy_features(map, test, delta, cfg) %*% fit$coef)
      correction <- rep(0, nrow(test))
      conditional_variance <- g$variance
    } else {
      ratio_log <- log_g_delta - log_e
      b <- drop(dh_expected_features(map, test,
        means = list(A = intervention_mean),
        variances = list(A = intervention_variance)) %*% fit$coef)
      if (nonlinear_a) {
        phi <- drop(dh_mixture_expected_features(map, test,
          kp$mean, kp$variance, mediator) %*% fit$coef)
        c_term <- drop(dh_mixture_expected_features(map, test,
          intervention_mean, intervention_variance, mediator) %*% fit$coef)
      } else {
        phi <- drop(dh_expected_features(map, test,
          means = list(A = kp$mean, M = mediator$mean),
          variances = list(A = kp$variance, M = mediator$variance)) %*% fit$coef)
        c_term <- drop(dh_expected_features(map, test,
          means = list(A = intervention_mean, M = mediator$mean),
          variances = list(A = intervention_variance, M = mediator$variance)) %*% fit$coef)
      }
      policy_mean <- b
      correction <- phi - c_term
      conditional_variance <- if (nonlinear_a) NA_real_ else e$variance
    }
    ratio <- exp(ratio_log)
    score <- ratio * (test$Y - observed) + policy_mean + correction
    if (any(!is.finite(c(score, ratio_log, ratio)))) {
      stop("Nonfinite Diaz-Hejazi score; no weight clipping is applied.")
    }
    diagnostics <- data.frame(
      target = target, adjustment = paste(adjust, collapse = "+"),
      n_train = nrow(train), n_test = nrow(test),
      outcome_features = map$n_features, outcome_ridge = outcome_ridge,
      outcome_condition = fit$condition,
      treatment_variance = conditional_variance,
      mediator_density = if (nonlinear_a) "Gaussian mixture over A|L" else "Gaussian M|L",
      quadrature_order = if (nonlinear_a) mediator$quadrature_order else 0L,
      ratio_mean = mean(ratio), ratio_sd = sd(ratio),
      ratio_min = min(ratio), ratio_max = max(ratio),
      ratio_ess = sum(ratio)^2 / sum(ratio^2),
      max_abs_log_ratio = max(abs(ratio_log)),
      policy_ratio_mean = NA_real_, policy_ratio_max = NA_real_,
      policy_ratio_denominator = NA_real_, weights_clipped = FALSE,
      stringsAsFactors = FALSE)
    list(score = score, diagnostics = diagnostics,
         components = data.frame(m = observed, ratio = ratio,
                                 policy_mean = policy_mean,
                                 treatment_correction = correction))
  }
  psi <- fit_outcome("psi", 0L)
  theta <- fit_outcome("theta", 1L)
  list(scores = cbind(psi = psi$score, theta = theta$score, mu = test$Y),
       diagnostics = rbind(psi$diagnostics, theta$diagnostics),
       components = list(psi = psi$components, theta = theta$components),
       adjustment = adjust, oracle_U = "U" %in% adjust,
       label = "Diaz-Hejazi one-step: Gaussian randomized-shift extension",
       estimand_family = "DH_independent_redraw")
}

# Structural causal truth under a fresh A_delta draw from g_delta(A|L),
# independent of the natural variables given the stated adjustment set L.
# These are CAUSAL truths, not the confounded observed-data functional to which
# an omitted-U estimator converges. The redraw policy itself changes with L.
# For nonlinear M, analytic Gaussian identities and deterministic quadrature
# evaluate the structural counterfactual law, not a confounded fitted limit.

# Linear loadings on independent (eps_X,U,eps_Z,eps_W,eps_A,eps_M). The Z -> A
# term makes the residual treatment covariance depend on which proxies are
# adjusted for; substituting only Var(U|L) is no longer sufficient.
# The row named M is the Gaussian core M0=M-g(X)-c_a*sin(A). With c_a=0 its
# covariance conditional on X agrees with M's; otherwise it supplies core
# tail precision only. Nonlinear mediator moments are handled separately.
dh_gaussian_covariance <- function(cfg = dgp_config()) {
  az <- if (is.null(cfg$az)) 0 else cfg$az
  xu <- dgp_xu(cfg)
  loadings <- rbind(X = c(sqrt(1 - xu^2), xu, 0, 0, 0, 0),
                    U = c(0, 1, 0, 0, 0, 0))
  loadings <- rbind(loadings,
    Z = .3 * loadings["X", ] + loadings["U", ] + c(0, 0, cfg$tau_z, 0, 0, 0),
    W = .3 * loadings["X", ] + loadings["U", ] + c(0, 0, 0, cfg$tau_w, 0, 0))
  treatment <- .5 * loadings["X", ] + cfg$au * loadings["U", ] +
    az * loadings["Z", ] + c(0, 0, 0, 0, 1, 0)
  mediator <- cfg$am * treatment + cfg$mu * loadings["U", ] +
    .3 * loadings["X", ] + c(0, 0, 0, 0, 0, 1)
  tcrossprod(rbind(loadings, A = treatment, M = mediator))
}

dh_conditional_covariance <- function(cfg, variables = c("A", "M", "U"), adjust = "X") {
  sigma <- dh_gaussian_covariance(cfg)
  conditional <- sigma[variables, variables, drop = FALSE] -
    sigma[variables, adjust, drop = FALSE] %*%
    solve(sigma[adjust, adjust, drop = FALSE], sigma[adjust, variables, drop = FALSE])
  conditional[abs(conditional) < 1e-14] <- 0
  conditional
}

truth_diaz_hejazi <- function(delta = 0.5, cfg = dgp_config(),
                              adjust = c("X", "Z", "W")) {
  adjust <- unique(as.character(adjust))
  if (!("X" %in% adjust) || !all(adjust %in% c("X", "Z", "W", "U"))) {
    stop("Diaz-Hejazi truth requires X and optionally Z, W, U.")
  }
  conditional <- dh_conditional_covariance(cfg, adjust = adjust)
  yam <- if (is.null(cfg$yam)) 0.2 else cfg$yam
  truth <- truth_stochastic_dgp(delta, cfg)
  sine_a_coefficient <- cfg$rho * dgp_m_sin_a(cfg)
  sigma <- dh_gaussian_covariance(cfg)
  average_covariance_am <- conditional["A", "M"] +
    sine_a_coefficient * conditional["A", "A"] * exp(-sigma["A", "A"] / 2)
  theta <- unname(truth["theta"]) - yam * average_covariance_am
  psi <- unname(truth["psi"]) - yam * cfg$mu * conditional["A", "U"]
  if (cfg$rho != 0 && sine_a_coefficient != 0) {
    co <- dgp_treatment_coefficients(cfg)
    covariance_au <- unname(co["bu"]) * (1 - dgp_xu(cfg)^2)
    psi <- psi + cfg$rho * .2 *
      (population_mediator_sine(delta, cfg, cov_au = covariance_au - conditional["A", "U"],
                                 quadrature_order = 64L) -
       population_mediator_sine(delta, cfg, cov_au = covariance_au, quadrature_order = 64L))
  } else if (cfg$rho != 0) {
    var_m_given_x <- sigma["M", "M"] - sigma["M", "X"]^2
    sine_mean <- normal_expectation(function(x) {
      sin(sigma["M", "X"] * x + mediator_nonlinear_offset(x, cfg) +
            cfg$am * delta * policy_mean_fraction(x, cfg))
    })
    psi <- psi + cfg$rho * 0.2 *
      exp(-0.5 * (var_m_given_x + cfg$am^2 * (cfg$noise_scale * delta)^2)) *
      expm1(cfg$am * cfg$mu * conditional["A", "U"]) * sine_mean
  }
  mu <- unname(truth["mu"])
  c(mu = mu, theta = theta, psi = psi, PIIE = psi - theta,
    PIDE = theta - mu, PIE = psi - mu)
}

# DGP-level positivity/moment diagnostic; NEVER used to fit or tune nuisances.
# For theta write V_A=Var(A|L), V_M=Var(M|L), beta=Cov(A,M|L)/V_M,
# V_e=Var(A|M,L), and V_delta=V_A+s_delta^2. For the ratio
# R=g_delta(A|L)/e(A|M,L), E[R^p] is finite exactly when
# P_p = (1-p)/V_e * [[1,-beta],[-beta,beta^2]]
#                         + diag(p/V_delta, 1/V_M)
# is positive definite. This follows by collecting the quadratic exponent
# in R^p times the joint Gaussian density of (A,M)|L. The bounded X-dependent
# shift affects linear terms only. The psi ratio uses the analogous 1D test.
# Bounded sin(A)/sin(X) perturbations change densities by at most exponential
# linear factors, preserving the strict-sign quadratic tail test below. These
# covariance/correlation entries describe the Gaussian core, not nonlinear M.
# At a zero precision boundary the test is inconclusive. Fourth moments are
# diagnostic, not required by the Gaussian CLT.
dh_policy_moment_diagnostics <- function(delta = 0.5, cfg = dgp_config(),
                                          adjust = c("X", "Z", "W")) {
  adjust <- unique(as.character(adjust))
  if (!("X" %in% adjust) || !all(adjust %in% c("X", "Z", "W", "U"))) {
    stop("Diaz-Hejazi moment diagnostics require X and optionally Z, W, U.")
  }
  conditional <- dh_conditional_covariance(cfg, adjust = adjust)
  latent_variance <- conditional["U", "U"]
  va <- conditional["A", "A"]
  vm <- conditional["M", "M"]
  covariance <- conditional["A", "M"]
  beta <- covariance / vm
  ve <- va - covariance^2 / vm
  vd <- va + (cfg$noise_scale * delta)^2
  minimum_precision <- function(target, order) {
    if (target == "psi") return((1 - order) / va + order / vd)
    precision <- (1 - order) / ve *
      matrix(c(1, -beta, -beta, beta^2), 2L, 2L) +
      diag(c(order / vd, 1 / vm))
    min(eigen(precision, symmetric = TRUE, only.values = TRUE)$values)
  }
  targets <- c("psi", "theta")
  second <- vapply(targets, minimum_precision, numeric(1), order = 2)
  fourth <- vapply(targets, minimum_precision, numeric(1), order = 4)
  finite_moment <- function(precision) {
    ifelse(precision > 1e-12, TRUE, ifelse(precision < -1e-12, FALSE, NA))
  }
  data.frame(target = targets, adjustment = paste(adjust, collapse = "+"),
    latent_conditional_variance = latent_variance,
    treatment_mediator_correlation = covariance / sqrt(va * vm),
    second_min_precision_eigenvalue = unname(second),
    fourth_min_precision_eigenvalue = unname(fourth),
    moment_basis = if (cfg$rho * dgp_m_sin_a(cfg) != 0)
      "Gaussian-core strict tail precision; bounded nonlinear perturbation" else
      "Conditional Gaussian precision",
    finite_second_moment = unname(finite_moment(second)),
    finite_fourth_moment = unname(finite_moment(fourth)), row.names = NULL)
}
