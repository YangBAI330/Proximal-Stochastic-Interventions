# Regularized minimax estimation in explicit RKHS coordinates.
#
# All empirical inner products are divided by the training sample size.
# No latent variable, known bridge, causal truth, or coverage value is used.
# These routines accept EFFECTIVE penalties. If a multiplier is intended to
# shrink with n, the caller must divide it by n before calling these functions.
# Default feature maps concatenate a polynomial RKHS and whitened Gaussian
# landmark coordinates. Thus ||alpha||^2 is the critic RKHS squared norm,
# while beta' P beta is the bridge squared seminorm (intercept unpenalized).
# This is Gaussian RKHS estimation restricted to a Nyström landmark subspace;
# the legacy raw-RBF map instead defines its own finite-feature kernel.
#
# Outcome objective:
# min_beta max_alpha 2 E_n[(Y-H beta)(F alpha)]
#   - E_n[(F alpha)^2] - gamma ||alpha||^2
#   + lambda beta' P beta.
#
# Treatment objective:
# min_beta max_alpha 2 alpha'{E_n[T Q beta]-E_n[K T]}
#   - E_n[(T alpha)^2] - gamma ||alpha||^2
#   + lambda beta' P beta.
# K T is the row-wise policy integral of the CRITIC features, with the
# natural observed mediator held fixed for the mediation bridge.
#
# Polynomial-only maps are finite-sieve benchmarks. A q sieve that balances
# a correctly specified h sieve need not recover the full treatment bridge;
# its variance is not automatically the unrestricted efficiency bound.

.mm_matrix <- function(x, label) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (length(dim(x)) != 2L || nrow(x) < 1L || ncol(x) < 1L ||
      any(!is.finite(x))) stop(label, " must be a finite, nonempty matrix.")
  x
}

.mm_penalty <- function(p, penalty) {
  if (is.null(penalty)) {
    # Feature-map convention: the first column is the intercept.
    penalty <- c(0, rep(1, p - 1L))
  }
  if (is.vector(penalty) && length(penalty) == p) {
    if (any(!is.finite(penalty)) || any(penalty < 0)) {
      stop("Diagonal penalty entries must be finite and nonnegative.")
    }
    return(diag(penalty, nrow = p, ncol = p))
  }
  penalty <- .mm_matrix(penalty, "penalty")
  if (!identical(dim(penalty), c(p, p))) stop("Wrong penalty dimension.")
  if (max(abs(penalty - t(penalty))) > 1e-10) stop("Penalty must be symmetric.")
  if (min(eigen(penalty, symmetric = TRUE, only.values = TRUE)$values) < -1e-10) {
    stop("Penalty must be positive semidefinite.")
  }
  penalty
}

# Cholesky is used whenever possible. The disclosed spectral fallback uses
# a numerical pseudoinverse; no estimates or weights are clipped. A rank-
# deficient bridge normal matrix is returned with its rank in diagnostics.
.mm_solve <- function(a, b, relative_tolerance = 1e-11,
                      compute_diagnostics = TRUE) {
  a <- (a + t(a)) / 2
  b <- as.matrix(b)
  ch <- tryCatch(chol(a), error = function(e) NULL)
  if (!is.null(ch)) {
    sol <- backsolve(ch, forwardsolve(t(ch), b))
    rc <- if (compute_diagnostics) rcond(a) else NA_real_
    return(list(solution = sol, method = "chol", rank = nrow(a),
                condition = if (!compute_diagnostics) NA_real_ else
                  if (is.finite(rc) && rc > 0) 1 / rc else Inf,
                relative_tolerance = relative_tolerance))
  }
  ee <- eigen(a, symmetric = TRUE)
  scale <- max(1, max(abs(ee$values)))
  tol <- relative_tolerance * scale
  if (min(ee$values) < -100 * tol) {
    stop("A minimax system is materially indefinite; check feature construction.")
  }
  keep <- ee$values > tol
  if (!any(keep)) stop("Minimax system has numerical rank zero.")
  u <- ee$vectors[, keep, drop = FALSE]
  sol <- u %*% (crossprod(u, b) / ee$values[keep])
  list(solution = sol, method = "spectral_pseudoinverse", rank = sum(keep),
       condition = if (all(keep)) max(ee$values) / min(ee$values) else Inf,
       relative_tolerance = relative_tolerance)
}

.mm_prepare_system <- function(cross_moment, rhs, critic_gram, gamma,
                               compute_diagnostics = TRUE) {
  p <- ncol(cross_moment)
  cg <- critic_gram + diag(gamma, nrow(critic_gram))
  gi <- .mm_solve(cg, cbind(cross_moment, rhs),
                  compute_diagnostics = compute_diagnostics)
  wb <- gi$solution[, seq_len(p), drop = FALSE]
  wr <- gi$solution[, p + 1L, drop = FALSE]
  list(wb = wb, wr = wr, normal = crossprod(cross_moment, wb),
       nrhs = crossprod(cross_moment, wr), critic_solve = gi)
}

.mm_fit_system <- function(cross_moment, rhs, critic_gram,
                           lambda, gamma, penalty = NULL, prepared = NULL,
                           compute_diagnostics = TRUE) {
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      length(gamma) != 1L || !is.finite(gamma) || gamma < 0) {
    stop("lambda and gamma must be finite nonnegative scalars.")
  }
  p <- ncol(cross_moment)
  pm <- .mm_penalty(p, penalty)
  if (is.null(prepared)) {
    prepared <- .mm_prepare_system(cross_moment, rhs, critic_gram, gamma,
                                   compute_diagnostics)
  }
  gi <- prepared$critic_solve
  wb <- prepared$wb
  wr <- prepared$wr
  normal <- prepared$normal + lambda * pm
  nrhs <- prepared$nrhs
  ns <- .mm_solve(normal, nrhs, compute_diagnostics = compute_diagnostics)
  beta <- drop(ns$solution)
  residual <- drop(cross_moment %*% beta - rhs)
  weighted_residual <- drop(wb %*% beta - wr)
  discrepancy <- sum(residual * weighted_residual)
  # Tiny negative values can occur only from roundoff in a PSD quadratic form.
  if (discrepancy < -1e-8 * (1 + sum(residual^2))) {
    stop("Negative projected discrepancy outside numerical tolerance.")
  }
  list(coef = beta, lambda = lambda, gamma = gamma,
       diagnostics = list(moment_residual = residual,
         moment_residual_norm = sqrt(sum(residual^2)),
         projected_loss = discrepancy,
         squared_penalty_norm = drop(crossprod(beta, pm %*% beta)),
         objective = discrepancy + lambda * drop(crossprod(beta, pm %*% beta)),
         condition = ns$condition, rank = ns$rank,
         solve_method = ns$method, critic_condition = gi$condition,
         critic_rank = gi$rank, critic_solve_method = gi$method,
         normal_equation_residual = max(abs(normal %*% beta - nrhs))))
}

fit_minimax_bridge <- function(H, F, y, lambda, gamma, penalty = NULL) {
  H <- .mm_matrix(H, "H")
  F <- .mm_matrix(F, "F")
  y <- as.numeric(y)
  n <- nrow(H)
  if (nrow(F) != n || length(y) != n || any(!is.finite(y))) {
    stop("H, F, and y must have matching finite observations.")
  }
  ans <- .mm_fit_system(crossprod(F, H) / n,
    matrix(crossprod(F, y) / n, ncol = 1L), crossprod(F) / n,
    lambda, gamma, penalty)
  ans$kind <- "outcome"
  ans$n <- n
  ans
}

fit_minimax_treatment <- function(Q, T, KT, lambda, gamma, penalty = NULL) {
  Q <- .mm_matrix(Q, "Q")
  T <- .mm_matrix(T, "T")
  KT <- .mm_matrix(KT, "KT")
  n <- nrow(Q)
  if (nrow(T) != n || !identical(dim(KT), dim(T))) {
    stop("Q, T, and KT have incompatible dimensions.")
  }
  ans <- .mm_fit_system(crossprod(T, Q) / n,
    matrix(colMeans(KT), ncol = 1L), crossprod(T) / n,
    lambda, gamma, penalty)
  ans$kind <- "treatment"
  ans$n <- n
  ans
}

# Validation loss is a held-out projected conditional-moment discrepancy.
# evaluation_gamma is kept FIXED when comparing candidate training gammas,
# preventing candidates from winning merely by rescaling their own loss.
minimax_validation_loss <- function(moment, critic,
                                    evaluation_gamma = 0.01) {
  critic <- .mm_matrix(critic, "validation critic")
  moment <- as.numeric(moment)
  if (length(moment) != ncol(critic) || any(!is.finite(moment)) ||
      length(evaluation_gamma) != 1L || !is.finite(evaluation_gamma) ||
      evaluation_gamma <= 0) stop("Invalid validation moment or penalty.")
  cg <- crossprod(critic) / nrow(critic) +
    diag(evaluation_gamma, ncol(critic))
  weighted <- .mm_solve(cg, moment)$solution
  drop(crossprod(moment, weighted))
}

.mm_tuning_setup <- function(n, inner_fold_id, lambda_grid, gamma_grid) {
  if (length(inner_fold_id) != n || anyNA(inner_fold_id)) {
    stop("inner_fold_id must label every outer-training observation.")
  }
  folds <- unique(inner_fold_id)
  if (length(folds) < 2L || any(tabulate(match(inner_fold_id, folds)) < 2L)) {
    stop("Use at least two inner folds with at least two observations each.")
  }
  if (!length(lambda_grid) || !length(gamma_grid) ||
      any(!is.finite(lambda_grid)) || any(lambda_grid < 0) ||
      any(!is.finite(gamma_grid)) || any(gamma_grid < 0)) {
    stop("Invalid effective penalty grids.")
  }
  list(folds = folds,
       grid = expand.grid(lambda = unique(lambda_grid), gamma = unique(gamma_grid),
                          KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
}

.mm_tune <- function(kind, primary, critic, response, inner_fold_id,
                     lambda_grid, gamma_grid, evaluation_gamma, penalty) {
  primary <- .mm_matrix(primary, "primary features")
  critic <- .mm_matrix(critic, "critic features")
  n <- nrow(primary)
  if (nrow(critic) != n) stop("Feature row counts must agree.")
  if (length(evaluation_gamma) != 1L || !is.finite(evaluation_gamma) ||
      evaluation_gamma <= 0) stop("evaluation_gamma must be positive and finite.")
  if (kind == "outcome") {
    response <- as.numeric(response)
    if (length(response) != n || any(!is.finite(response))) stop("Invalid response.")
  } else {
    response <- .mm_matrix(response, "policy-transformed critic")
    if (!identical(dim(response), dim(critic))) stop("Invalid policy features.")
  }
  setup <- .mm_tuning_setup(n, inner_fold_id, lambda_grid, gamma_grid)
  grid <- setup$grid
  losses <- matrix(NA_real_, nrow(grid), length(setup$folds))
  messages <- matrix("", nrow(grid), length(setup$folds))
  fold_sizes <- integer(length(setup$folds))
  for (ff in seq_along(setup$folds)) {
    valid <- which(inner_fold_id == setup$folds[ff])
    train <- which(inner_fold_id != setup$folds[ff])
    fold_sizes[ff] <- length(valid)
    # Cache training and validation moments once per fold. Neither depends
    # on the candidate regularization parameters. This is algebraically the
    # same held-out discrepancy as multiplying row-level residuals each time.
    xt <- primary[train, , drop = FALSE]
    zt <- critic[train, , drop = FALSE]
    xv <- primary[valid, , drop = FALSE]
    zv <- critic[valid, , drop = FALSE]
    train_cross <- crossprod(zt, xt) / length(train)
    train_gram <- crossprod(zt) / length(train)
    valid_cross <- crossprod(zv, xv) / length(valid)
    if (kind == "outcome") {
      train_rhs <- matrix(crossprod(zt, response[train]) / length(train), ncol = 1L)
      valid_rhs <- drop(crossprod(zv, response[valid])) / length(valid)
    } else {
      train_rhs <- matrix(colMeans(response[train, , drop = FALSE]), ncol = 1L)
      valid_rhs <- colMeans(response[valid, , drop = FALSE])
    }
    valid_gram <- crossprod(zv) / length(valid) +
      diag(evaluation_gamma, ncol(zv))
    valid_inverse <- .mm_solve(valid_gram, diag(ncol(zv)),
                               compute_diagnostics = FALSE)$solution
    # A critic solve is shared by every lambda candidate with the same gamma.
    gamma_values <- unique(grid$gamma)
    prepared <- lapply(gamma_values, function(gamma) {
      tryCatch(.mm_prepare_system(train_cross, train_rhs, train_gram, gamma,
                                  compute_diagnostics = FALSE),
               error = function(e) e)
    })
    for (gg in seq_len(nrow(grid))) {
      one <- tryCatch({
        cached <- prepared[[match(grid$gamma[gg], gamma_values)]]
        if (inherits(cached, "error")) stop(conditionMessage(cached))
        fit <- .mm_fit_system(train_cross, train_rhs, train_gram,
          grid$lambda[gg], grid$gamma[gg], penalty, prepared = cached,
          compute_diagnostics = FALSE)
        moment <- drop(valid_cross %*% fit$coef) - valid_rhs
        # Sign is irrelevant to this quadratic form for the outcome bridge.
        drop(crossprod(moment, valid_inverse %*% moment))
      }, error = function(e) e)
      if (inherits(one, "error")) {
        losses[gg, ff] <- Inf
        messages[gg, ff] <- conditionMessage(one)
      } else losses[gg, ff] <- one
    }
  }
  grid$cv_loss <- drop(losses %*% (fold_sizes / sum(fold_sizes)))
  grid$failed_folds <- rowSums(!is.finite(losses))
  if (!any(is.finite(grid$cv_loss))) {
    stop("All minimax tuning candidates failed: ",
         paste(unique(messages[nzchar(messages)]), collapse = " | "))
  }
  best <- which.min(grid$cv_loss)
  if (kind == "outcome") {
    fit <- fit_minimax_bridge(primary, critic, response,
      grid$lambda[best], grid$gamma[best], penalty)
  } else {
    fit <- fit_minimax_treatment(primary, critic, response,
      grid$lambda[best], grid$gamma[best], penalty)
  }
  list(fit = fit, selected = grid[best, , drop = FALSE], cv_table = grid,
       fold_losses = losses, fold_errors = messages,
       evaluation_gamma = evaluation_gamma)
}

tune_minimax_bridge <- function(H, F, y, inner_fold_id,
                                lambda_grid = c(1e-6, 1e-4, 1e-2),
                                gamma_grid = 0.01,
                                evaluation_gamma = 0.01, penalty = NULL) {
  .mm_tune("outcome", H, F, y, inner_fold_id, lambda_grid, gamma_grid,
           evaluation_gamma, penalty)
}

tune_minimax_treatment <- function(Q, T, KT, inner_fold_id,
                                   lambda_grid = c(1e-6, 1e-4, 1e-2),
                                   gamma_grid = 0.01,
                                   evaluation_gamma = 0.01, penalty = NULL) {
  .mm_tune("treatment", Q, T, KT, inner_fold_id, lambda_grid, gamma_grid,
           evaluation_gamma, penalty)
}

# The training systems have identical left-hand sides across policies. Solve
# all policy right-hand sides together, retaining the ordinary minimax penalty
# (the first coordinate is the unpenalized intercept).
.mm_treatment_grid_fits <- function(cross, gram, rhs, grid) {
  fits <- vector("list", nrow(grid))
  p <- ncol(cross)
  penalty <- c(0, rep(1, p - 1L))
  for (gamma in unique(grid$gamma)) {
    weighted <- tryCatch(.mm_solve(gram + diag(gamma, nrow(gram)),
      cbind(cross, rhs), compute_diagnostics = FALSE)$solution,
      error = function(e) NULL)
    if (is.null(weighted)) next
    normal <- crossprod(cross, weighted[, seq_len(p), drop = FALSE])
    projected_rhs <- crossprod(cross, weighted[, p + seq_len(ncol(rhs)), drop = FALSE])
    for (i in which(grid$gamma == gamma)) {
      system <- normal
      diag(system) <- diag(normal) + grid$lambda[i] * penalty
      fitted <- tryCatch(.mm_solve(system, projected_rhs,
        compute_diagnostics = FALSE)$solution, error = function(e) NULL)
      fits[i] <- list(fitted)
    }
  }
  fits
}

# Fit the same treatment bridges as separate tune_minimax_treatment() calls.
# Supply either a list of row-level policy-transformed critic matrices, or
# list(by_fold = means) where means[[i]] has one row per critic feature and
# one column per policy. Each column is the mean over unique(inner_fold_id)[i].
# The latter form allows callers to discard each row-level matrix immediately.
tune_minimax_treatment_grid <- function(Q, T, policy_moments, inner_fold_id,
                                        lambda_grid = c(1e-6, 1e-4, 1e-2),
                                        gamma_grid = 0.01, evaluation_gamma = 0.01) {
  Q <- .mm_matrix(Q, "treatment features")
  T <- .mm_matrix(T, "critic features")
  n <- nrow(Q)
  if (nrow(T) != n || !is.list(policy_moments) || !length(policy_moments))
    stop("Supply matching Q and T rows and a nonempty list of policy moments.")
  if (length(evaluation_gamma) != 1L || !is.finite(evaluation_gamma) || evaluation_gamma <= 0)
    stop("evaluation_gamma must be positive and finite.")
  setup <- .mm_tuning_setup(n, inner_fold_id, lambda_grid, gamma_grid)
  grid <- setup$grid
  groups <- lapply(setup$folds, function(fold) which(inner_fold_id == fold))
  sizes <- lengths(groups)
  if (identical(names(policy_moments), "by_fold")) {
    means <- policy_moments$by_fold
    if (!is.list(means) || length(means) != length(groups)) stop("Supply one matrix per inner fold.")
    means <- lapply(means, .mm_matrix, label = "fold policy means")
    if (any(vapply(means, nrow, integer(1)) != ncol(T)) ||
        length(unique(vapply(means, ncol, integer(1)))) != 1L)
      stop("Fold means must have one row per critic feature and one column per policy.")
  } else {
    transformed <- lapply(policy_moments, .mm_matrix, label = "policy-transformed critic")
    if (any(!vapply(transformed, function(m) identical(dim(m), dim(T)), logical(1))))
      stop("Each policy-transformed critic must have the dimensions of T.")
    means <- lapply(groups, function(rows) {
      do.call(cbind, lapply(transformed, function(m) colMeans(m[rows, , drop = FALSE])))
    })
  }
  count <- ncol(means[[1L]])
  rhs_sum <- Reduce(`+`, Map(function(m, size) m * size, means, sizes))
  full_cross <- crossprod(T, Q)
  full_gram <- crossprod(T)
  losses <- matrix(0, nrow(grid), count)
  for (i in seq_along(groups)) {
    rows <- groups[[i]]
    nv <- sizes[i]
    nt <- n - nv
    Tv <- T[rows, , drop = FALSE]
    val_cross <- crossprod(Tv, Q[rows, , drop = FALSE])
    val_gram <- crossprod(Tv)
    val_rhs <- means[[i]]
    fits <- .mm_treatment_grid_fits((full_cross - val_cross) / nt,
      (full_gram - val_gram) / nt, (rhs_sum - nv * val_rhs) / nt, grid)
    val_weight <- .mm_solve(val_gram / nv + diag(evaluation_gamma, ncol(T)),
      diag(ncol(T)), compute_diagnostics = FALSE)$solution
    for (candidate in seq_len(nrow(grid))) {
      beta <- fits[[candidate]]
      if (is.null(beta)) {
        losses[candidate, ] <- Inf
        next
      }
      moment <- (val_cross / nv) %*% beta - val_rhs
      losses[candidate, ] <- losses[candidate, ] +
        (nv / n) * colSums(moment * (val_weight %*% moment))
    }
  }
  losses[!is.finite(losses)] <- Inf
  if (any(colSums(is.finite(losses)) == 0L)) stop("All minimax candidates failed for a treatment bridge.")
  best <- apply(losses, 2L, which.min)
  winners <- unique(best)
  fits <- .mm_treatment_grid_fits(full_cross / n, full_gram / n,
    rhs_sum / n, grid[winners, , drop = FALSE])
  if (any(vapply(fits, is.null, logical(1)))) stop("Failed to refit a selected treatment bridge.")
  coef <- do.call(cbind, lapply(seq_len(count), function(j)
    fits[[match(best[j], winners)]][, j]))
  selected <- grid[best, , drop = FALSE]
  rownames(selected) <- NULL
  selected$cv_loss <- losses[cbind(best, seq_len(count))]
  list(coef = coef, selected = selected, cv_loss = losses)
}
