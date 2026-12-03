# Conventional estimators matched to the SAME fixed stochastic kernel.
#
# These are custom one-step and Gaussian-loss CV-TMLE estimators of E[K_delta m_j], with
# m_psi(a,L) = E[Y | A=a,L] and m_theta(a,M,L) = E[Y | A=a,M,L].
# Under the relevant no-unmeasured-confounding assumptions, these statistical
# functionals equal the causal targets. With omitted U, that equality may fail.
# They are not calls to, or unchanged implementations of, txshift or medshift.
#
# All model fitting is performed on the supplied training data. Cross-fitting,
# covariance-aware effect contrasts, and confidence intervals are handled by
# the simulation driver. DR scores and targeting components are exposed;
# target_conventional_cv() targets the pooled out-of-fold components.
# OR/IPW contributions are returned separately for point-estimation diagnostics:
# their sample variances alone do NOT account for nuisance estimation.

conventional_check_data <- function(train, test, adjust) {
  adjust <- unique(as.character(adjust))
  if (!length(adjust) || !("X" %in% adjust)) {
    stop("Conventional adjustment must contain X: this kernel depends on X.")
  }
  if (any(adjust %in% c("A", "M", "Y", "eps_M", "eps_Y"))) {
    stop("adjust must contain baseline covariates only; M is added for theta.")
  }
  required <- unique(c("A", "M", "Y", "X", adjust))
  for (label in c("train", "test")) {
    dat <- if (label == "train") train else test
    absent <- setdiff(required, names(dat))
    if (length(absent)) {
      stop(label, " data lack: ", paste(absent, collapse = ", "))
    }
    valid <- vapply(dat[required], function(x) is.numeric(x) &&
                      all(is.finite(x)), logical(1))
    if (!all(valid)) {
      stop(label, " contains nonnumeric/nonfinite values in: ",
           paste(required[!valid], collapse = ", "))
    }
  }
  if (nrow(train) < 5L || nrow(test) < 1L) {
    stop("Conventional fits need at least five training and one test record.")
  }
  adjust
}

conventional_ridge_fit <- function(design, y, lambda) {
  stopifnot(is.matrix(design), nrow(design) == length(y),
            length(lambda) == 1L, is.finite(lambda), lambda > 0)
  p <- ncol(design)
  penalty <- rep(lambda, p)
  # Shared feature maps put the intercept in their first column.
  if (all(abs(design[, 1L] - 1) < 1e-12)) penalty[1L] <- 0
  normal <- crossprod(design) / nrow(design) + diag(penalty, p)
  rhs <- crossprod(design, y) / nrow(design)
  ch <- tryCatch(chol(normal), error = function(e) NULL)
  if (is.null(ch)) {
    stop("Conventional outcome normal matrix is not positive definite.")
  }
  coef <- as.vector(backsolve(ch, forwardsolve(t(ch), rhs)))
  if (any(!is.finite(coef))) stop("Nonfinite conventional outcome coefficients.")
  list(coef = coef, condition = kappa(normal, exact = FALSE), lambda = lambda)
}

# Exact K_delta r(A,C), holding C (including factual M for theta) fixed.
# For z=a-mu(C), the Gaussian density ratio is exp(alpha*z^2+beta*z+constant).
# The expression below integrates this ratio under the treatment kernel.
conventional_policy_ratio <- function(test, natural_mean, sigma2, delta, cfg) {
  kp <- policy_parameters(test, delta, cfg)
  s2 <- kp$variance
  alpha <- s2 / (2 * sigma2 * (sigma2 + s2))
  beta <- kp$shift / (sigma2 + s2)
  constant <- -0.5 * log1p(s2 / sigma2) - kp$shift^2 / (2 * (sigma2 + s2))
  z_mean <- test$A - natural_mean + kp$shift
  denominator <- 1 - 2 * alpha * s2
  if (!is.finite(denominator) || denominator <= 0) {
    stop("K_delta r is not integrable for the fitted treatment variance.")
  }
  log_kr <- -0.5 * log(denominator) + alpha * z_mean^2 +
    beta * z_mean + constant +
    s2 * (2 * alpha * z_mean + beta)^2 / (2 * denominator)
  kr <- exp(log_kr)
  if (any(!is.finite(log_kr)) || any(!is.finite(kr))) {
    stop("Nonfinite K_delta r; no clipping is applied.")
  }
  list(kr = kr, log_kr = log_kr, integrability_denominator = denominator)
}

# A | C is Gaussian with linear conditional mean for every supplied DGP.
# Unobserved U does not invalidate this observed-data distributional fact.
conventional_density_fit <- function(train, test, covariates, delta, cfg) {
  x_train <- cbind(`(Intercept)` = 1, as.matrix(train[covariates]))
  x_test <- cbind(`(Intercept)` = 1, as.matrix(test[covariates]))
  fit <- stats::lm.fit(x_train, train$A)
  if (fit$rank != ncol(x_train) || any(!is.finite(fit$coefficients))) {
    stop("Conventional treatment-density design is rank deficient.")
  }
  dof <- nrow(x_train) - fit$rank
  if (dof < 2L) stop("Insufficient residual degrees of freedom for density fit.")
  sigma2 <- sum(fit$residuals^2) / dof
  if (!is.finite(sigma2) || sigma2 <= 0) {
    stop("Invalid conditional treatment variance.")
  }
  natural_mean <- as.vector(x_test %*% fit$coefficients)
  kp <- policy_parameters(test, delta, cfg)
  # Given C, X is fixed. Convolution with the Gaussian kernel adds its
  # mean shift and variance to the fitted conditional law of natural A.
  log_ratio <- stats::dnorm(test$A,
    mean = natural_mean + kp$shift,
    sd = sqrt(sigma2 + kp$variance), log = TRUE) -
    stats::dnorm(test$A, mean = natural_mean, sd = sqrt(sigma2), log = TRUE)
  ratio <- exp(log_ratio)
  if (any(!is.finite(log_ratio)) || any(!is.finite(ratio))) {
    stop("Nonfinite conventional density ratio; no weight clipping is applied.")
  }
  policy_ratio <- conventional_policy_ratio(test, natural_mean, sigma2, delta, cfg)
  list(ratio = ratio, log_ratio = log_ratio, sigma2 = sigma2,
       coefficients = fit$coefficients, natural_mean = natural_mean,
       policy_ratio = policy_ratio$kr, log_policy_ratio = policy_ratio$log_kr,
       policy_ratio_denominator = policy_ratio$integrability_denominator)
}

fit_conventional_fold <- function(train, test, delta = 0.5,
                                  cfg = dgp_config(),
                                  adjust = c("X", "Z", "W"),
                                  degree = 2L, n_rbf = 0L,
                                  bandwidth = 1.5,
                                  outcome_ridge = 1e-6,
                                  seed = NULL) {
  adjust <- conventional_check_data(train, test, adjust)
  fit_target <- function(target, offset) {
    covariates <- if (target == "theta") c("M", adjust) else adjust
    variables <- unique(c("A", covariates))
    feature_seed <- if (is.null(seed)) NULL else as.integer(seed + offset)
    feature_map <- fit_feature_map(train, vars = variables, degree = degree,
                                  n_rbf = n_rbf, bandwidth = bandwidth,
                                  seed = feature_seed, kernel = "feature")
    design_train <- eval_features(feature_map, train)
    design_test <- eval_features(feature_map, test)
    design_policy <- policy_features(feature_map, test, delta, cfg)
    outcome_fit <- conventional_ridge_fit(design_train, train$Y, outcome_ridge)
    outcome_mean <- as.vector(design_test %*% outcome_fit$coef)
    policy_mean <- as.vector(design_policy %*% outcome_fit$coef)
    density_fit <- conventional_density_fit(train, test, covariates, delta, cfg)
    ratio <- density_fit$ratio
    dr <- policy_mean + ratio * (test$Y - outcome_mean)
    ipw <- ratio * test$Y
    if (any(!is.finite(c(outcome_mean, policy_mean, dr, ipw)))) {
      stop("Nonfinite conventional score for ", target, ".")
    }
    ess <- if (sum(ratio^2) == 0) NA_real_ else sum(ratio)^2 / sum(ratio^2)
    diagnostics <- data.frame(
      target = target, adjustment = paste(adjust, collapse = "+"),
      n_train = nrow(train), n_test = nrow(test),
      outcome_features = ncol(design_train), outcome_ridge = outcome_ridge,
      outcome_condition = outcome_fit$condition,
      treatment_variance = density_fit$sigma2,
      ratio_mean = mean(ratio), ratio_sd = if (length(ratio) > 1L) sd(ratio) else NA_real_,
      ratio_min = min(ratio), ratio_max = max(ratio), ratio_ess = ess,
      max_abs_log_ratio = max(abs(density_fit$log_ratio)),
      policy_ratio_mean = mean(density_fit$policy_ratio),
      policy_ratio_max = max(density_fit$policy_ratio),
      policy_ratio_denominator = density_fit$policy_ratio_denominator,
      weights_clipped = FALSE, stringsAsFactors = FALSE)
    components <- data.frame(m = outcome_mean, km = policy_mean,
                             r = ratio, kr = density_fit$policy_ratio)
    list(DR = dr, OR = policy_mean, IPW = ipw, components = components,
         diagnostics = diagnostics)
  }
  psi <- fit_target("psi", 0L)
  theta <- fit_target("theta", 1L)
  make_matrix <- function(label) {
    cbind(psi = psi[[label]], theta = theta[[label]], mu = test$Y)
  }
  dr <- make_matrix("DR")
  or <- make_matrix("OR")
  ipw <- make_matrix("IPW")
  list(scores = list(DR = dr),
       components = list(psi = psi$components, theta = theta$components),
       point_contributions = list(OR = or, IPW = ipw),
       estimates = list(DR = colMeans(dr), OR = colMeans(or), IPW = colMeans(ipw)),
       diagnostics = rbind(psi$diagnostics, theta$diagnostics),
       adjustment = adjust,
       oracle_U = "U" %in% adjust,
       label = "Kernel-matched conventional stochastic-intervention one-step",
       inference = paste("Use out-of-fold DR scores, or target pooled components",
                         "with target_conventional_cv(), then use joint contrasts."))
}

# Cross-validated TMLE with a one-dimensional Gaussian identity-link
# fluctuation m_epsilon=m+epsilon*r, fitted on pooled out-of-fold predictions.
# For an unbounded continuous outcome, least-squares Gaussian loss is used;
# no rescaling or logistic fluctuation is imposed. K m_epsilon=K m+epsilon*K r
# is integrated analytically, preserving the exact same policy and estimand.
# This is a custom kernel-matched implementation, not official txshift output.
target_conventional_cv <- function(components, Y) {
  required <- c("m", "km", "r", "kr")
  if (!all(c("psi", "theta") %in% names(components))) {
    stop("components must contain pooled out-of-fold psi and theta components.")
  }
  if (!is.numeric(Y) || !length(Y) || any(!is.finite(Y))) {
    stop("Y must be a nonempty finite numeric vector.")
  }
  target_one <- function(target) {
    co <- as.data.frame(components[[target]])
    if (!all(required %in% names(co)) || nrow(co) != length(Y) ||
        any(!is.finite(as.matrix(co[required])))) {
      stop("Invalid pooled targeting components for ", target, ".")
    }
    if (any(co$r < 0) || any(co$kr < 0)) {
      stop("Conventional density ratios must be nonnegative.")
    }
    denominator <- sum(co$r^2)
    if (!is.finite(denominator) || denominator <= 0) {
      stop("Invalid Gaussian fluctuation denominator for ", target, ".")
    }
    epsilon <- sum(co$r * (Y - co$m)) / denominator
    m_star <- co$m + epsilon * co$r
    km_star <- co$km + epsilon * co$kr
    weighted_residual <- co$r * (Y - m_star)
    score <- km_star + weighted_residual
    if (any(!is.finite(c(epsilon, m_star, km_star, weighted_residual, score)))) {
      stop("Nonfinite Gaussian-loss targeting result for ", target, ".")
    }
    plugin <- mean(km_star)
    list(score = score, plugin = plugin,
         targeted_components = data.frame(m = m_star, km = km_star,
                                           r = co$r, kr = co$kr),
         diagnostics = data.frame(target = target, epsilon = epsilon,
           fluctuation_denominator = denominator,
           weighted_residual_mean = mean(weighted_residual),
           score_mean_minus_plugin = mean(score) - plugin,
           stringsAsFactors = FALSE))
  }
  psi <- target_one("psi")
  theta <- target_one("theta")
  list(scores = cbind(psi = psi$score, theta = theta$score, mu = Y),
       estimates = c(psi = psi$plugin, theta = theta$plugin, mu = mean(Y)),
       components = list(psi = psi$targeted_components,
                         theta = theta$targeted_components),
       diagnostics = rbind(psi$diagnostics, theta$diagnostics),
       label = "Kernel-matched conventional Gaussian-loss CV-TMLE")
}
