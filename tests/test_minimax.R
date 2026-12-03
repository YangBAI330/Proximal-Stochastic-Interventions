# Meaningful algebra and implementation checks for the minimax bridge solvers.
# Run from any working directory:
# Rscript /path/to/proximal_stochastic_simulation/tests/test_minimax.R
# Or source this file and call run_minimax_tests(project_dir).

run_minimax_tests <- function(project_dir) {
  project_dir <- normalizePath(project_dir, mustWork = TRUE)
  mm <- new.env(parent = globalenv())
  sys.source(file.path(project_dir, "R", "minimax.R"), envir = mm)
  assert_close <- function(actual, expected, tolerance, label) {
    error <- max(abs(actual - expected))
    if (!is.finite(error) || error > tolerance) {
      stop(label, ": maximum absolute error ", format(error),
           " exceeds ", format(tolerance), call. = FALSE)
    }
    invisible(error)
  }
  set.seed(74011)
  n <- 240L
  latent <- rnorm(n)
  a <- rnorm(n)
  H <- cbind(1, latent + 0.3 * rnorm(n), a)
  F <- cbind(1, latent + 0.3 * rnorm(n), a)
  beta <- c(0.3, 0.8, -0.4)
  y_exact <- drop(H %*% beta)

  # With zero bridge penalty and an exactly generated outcome, the minimax
  # normal equations recover all coefficients, not just the target mean.
  outcome_exact <- mm$fit_minimax_bridge(H, F, y_exact, 0, 0.01)
  assert_close(outcome_exact$coef, beta, 1e-9, "Exact outcome recovery")
  alpha <- c(1, 0.2, -0.1)
  KT_exact <- H * drop(F %*% alpha)
  treatment_exact <- mm$fit_minimax_treatment(F, H, KT_exact, 0, 0.01)
  assert_close(treatment_exact$coef, alpha, 1e-9, "Exact treatment recovery")

  # Independently minimize the reduced saddle objective using BFGS rather
  # than reproducing the solver's matrix formula.
  y <- y_exact + rnorm(n, sd = 0.4)
  lambda <- 0.01
  gamma <- 0.02
  B <- crossprod(F, H) / n
  rhs <- drop(crossprod(F, y)) / n
  gram <- crossprod(F) / n + gamma * diag(ncol(F))
  penalty <- diag(c(0, 1, 1))
  h_objective <- function(b) {
    residual <- rhs - drop(B %*% b)
    drop(crossprod(residual, solve(gram, residual)) +
           lambda * crossprod(b, penalty %*% b))
  }
  h_gradient <- function(b) {
    2 * drop(crossprod(B, solve(gram, drop(B %*% b) - rhs)) +
               lambda * penalty %*% b)
  }
  h_fit <- mm$fit_minimax_bridge(H, F, y, lambda, gamma)
  h_numeric <- optim(rep(0, ncol(H)), h_objective, h_gradient,
    method = "BFGS", control = list(reltol = 1e-13, maxit = 1000L))
  stopifnot(h_numeric$convergence == 0L)
  h_error <- assert_close(h_fit$coef, h_numeric$par, 1e-6,
                          "Outcome objective agrees with BFGS")
  assert_close(h_gradient(h_fit$coef), rep(0, ncol(H)), 1e-9,
               "Outcome objective gradient")

  # Overidentified treatment equation tests the sign and policy-moment RHS.
  Q <- cbind(1, matrix(rnorm(n * 3L), nrow = n))
  T <- cbind(Q, matrix(rnorm(n * 2L), nrow = n))
  KT <- T + matrix(rnorm(length(T), sd = 0.2), nrow = n)
  q_lambda <- 0.03
  A <- crossprod(T, Q) / n
  d <- colMeans(KT)
  q_gram <- crossprod(T) / n + gamma * diag(ncol(T))
  q_penalty <- diag(c(0, rep(1, ncol(Q) - 1L)))
  q_objective <- function(b) {
    residual <- drop(A %*% b) - d
    drop(crossprod(residual, solve(q_gram, residual)) +
           q_lambda * crossprod(b, q_penalty %*% b))
  }
  q_gradient <- function(b) {
    2 * drop(crossprod(A, solve(q_gram, drop(A %*% b) - d)) +
               q_lambda * q_penalty %*% b)
  }
  q_fit <- mm$fit_minimax_treatment(Q, T, KT, q_lambda, gamma)
  q_numeric <- optim(rep(0, ncol(Q)), q_objective, q_gradient,
    method = "BFGS", control = list(reltol = 1e-13, maxit = 1000L))
  stopifnot(q_numeric$convergence == 0L)
  q_error <- assert_close(q_fit$coef, q_numeric$par, 1e-6,
                          "Treatment objective agrees with BFGS")
  assert_close(q_gradient(q_fit$coef), rep(0, ncol(Q)), 1e-9,
               "Treatment objective gradient")

  # Under the identity policy, K T = T. A constant q=1 must satisfy every
  # critic moment even with different bridge and critic features. The
  # unpenalized intercept ensures ridge regularization preserves this fact.
  q_identity <- mm$fit_minimax_treatment(Q, T, T, 0.01, 0.02)
  assert_close(q_identity$coef, c(1, rep(0, ncol(Q) - 1L)), 1e-9,
               "Identity-policy treatment bridge")
  assert_close(drop(Q %*% q_identity$coef), rep(1, n), 1e-9,
               "Identity-policy treatment weights")

  fallback <- mm$.mm_solve(diag(c(1, 0)), c(2, 0))
  stopifnot(fallback$rank == 1L,
            fallback$method == "spectral_pseudoinverse")
  assert_close(drop(fallback$solution), c(2, 0), 1e-12,
               "Disclosed rank-deficient solve")

  # Fit in Gaussian kernel-section coordinates with c'K_CC c penalty, then
  # independently fit in whitened RKHS coordinates with Euclidean penalty.
  # Both candidate spaces and objectives agree; predictions must agree.
  locations <- seq(-1.7, 1.7, length.out = 6L)
  kernel <- function(x, z) exp(-outer(x, z, "-")^2 / 2)
  Kcc <- kernel(locations, locations)
  eig <- eigen(Kcc, symmetric = TRUE)
  whitening <- sweep(eig$vectors, 2L, sqrt(eig$values), "/")
  sections <- cbind(1, kernel(latent, locations))
  whitened <- cbind(1, kernel(latent, locations) %*% whitening)
  section_penalty <- matrix(0, ncol(sections), ncol(sections))
  section_penalty[-1L, -1L] <- Kcc
  rkhs_critic <- cbind(F, latent^2, a^2, latent * a, latent^3)
  in_sections <- mm$fit_minimax_bridge(sections, rkhs_critic, y,
                                       lambda, gamma, section_penalty)
  in_rkhs <- mm$fit_minimax_bridge(whitened, rkhs_critic, y, lambda, gamma)
  assert_close(drop(sections %*% in_sections$coef),
               drop(whitened %*% in_rkhs$coef), 1e-7,
               "Gaussian RKHS norm coordinate invariance")
  assert_close(in_sections$diagnostics$squared_penalty_norm,
               in_rkhs$diagnostics$squared_penalty_norm, 1e-7,
               "Gaussian RKHS penalty coordinate invariance")

  # Compare cached CV to an independent row-residual implementation. This
  # checks candidate losses and selected penalties without using old code.
  folds <- rep(seq_len(3L), length.out = n)
  lambdas <- c(1e-5, 1e-3, 1e-2)
  gammas <- c(0.01, 0.1)
  evaluation_gamma <- 0.03
  reference_cv <- function(kind, primary, critic, response) {
    grid <- expand.grid(lambda = lambdas, gamma = gammas,
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    losses <- matrix(NA_real_, nrow(grid), length(unique(folds)))
    fold_sizes <- numeric(ncol(losses))
    for (f in seq_len(ncol(losses))) {
      validation <- which(folds == f)
      training <- which(folds != f)
      fold_sizes[f] <- length(validation)
      for (g in seq_len(nrow(grid))) {
        if (kind == "outcome") {
          fit <- mm$fit_minimax_bridge(primary[training, , drop = FALSE],
            critic[training, , drop = FALSE], response[training],
            grid$lambda[g], grid$gamma[g])
          residual <- response[validation] -
            drop(primary[validation, , drop = FALSE] %*% fit$coef)
          moment <- drop(crossprod(critic[validation, , drop = FALSE], residual)) /
            length(validation)
        } else {
          fit <- mm$fit_minimax_treatment(primary[training, , drop = FALSE],
            critic[training, , drop = FALSE], response[training, , drop = FALSE],
            grid$lambda[g], grid$gamma[g])
          predictions <- drop(primary[validation, , drop = FALSE] %*% fit$coef)
          moment <- colMeans(critic[validation, , drop = FALSE] * predictions -
                              response[validation, , drop = FALSE])
        }
        losses[g, f] <- mm$minimax_validation_loss(moment,
          critic[validation, , drop = FALSE], evaluation_gamma)
      }
    }
    mean_loss <- drop(losses %*% (fold_sizes / sum(fold_sizes)))
    list(losses = losses, selected = grid[which.min(mean_loss), , drop = FALSE])
  }
  h_cv <- mm$tune_minimax_bridge(H, F, y, folds, lambdas, gammas, evaluation_gamma)
  h_reference <- reference_cv("outcome", H, F, y)
  q_cv <- mm$tune_minimax_treatment(Q, T, KT, folds, lambdas, gammas,
                                   evaluation_gamma)
  q_reference <- reference_cv("treatment", Q, T, KT)
  assert_close(h_cv$fold_losses, h_reference$losses, 1e-10,
               "Cached outcome CV equivalence")
  assert_close(q_cv$fold_losses, q_reference$losses, 1e-10,
               "Cached treatment CV equivalence")
  stopifnot(h_cv$selected$lambda == h_reference$selected$lambda,
            h_cv$selected$gamma == h_reference$selected$gamma,
            q_cv$selected$lambda == q_reference$selected$lambda,
            q_cv$selected$gamma == q_reference$selected$gamma)

  cat("Minimax tests passed: exact recovery, independent objectives/gradients,",
      "RKHS norm invariance, identity policy, rank fallback, and cached CV equivalence.\n")
  invisible(list(outcome_bfgs_max_error = h_error,
                 treatment_bfgs_max_error = q_error))
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = FALSE)
  script <- sub("^--file=", "", arguments[grepl("^--file=", arguments)])
  if (!length(script)) stop("Cannot locate this test script; call run_minimax_tests(project_dir).")
  project_dir <- dirname(dirname(normalizePath(script[1L], mustWork = TRUE)))
  run_minimax_tests(project_dir)
}
