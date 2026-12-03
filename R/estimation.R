# Cross-fitted minimax and conventional stochastic-intervention estimators.
# True bridges, U, and population truths never enter feasible nuisance fitting.

simulation_control <- function(outer_folds = 5L, inner_folds = 3L,
                                degree = 2L, n_rbf = "auto", bandwidth = 1.5,
                                lambda_multipliers = c(0.001, 0.1, 10),
                                gamma_grid = 0.01, tune = TRUE,
                                include_sieve = FALSE, include_x_only = TRUE,
                                include_oracle_u = TRUE,
                                include_known_bridges = TRUE,
                                conventional_n_rbf = "auto", include_tmle = FALSE,
                                bridge_kernel = c("nystrom", "feature"),
                                include_diaz_hejazi = TRUE, methods = NULL) {
  bridge_kernel <- match.arg(bridge_kernel)
  main_proximal <- if (bridge_kernel == "feature") "PDML_minimax_RBF" else "PDML_minimax_RKHS"
  if (is.null(methods)) methods <- c(main_proximal,
    if (include_sieve) "PDML_minimax_sieve",
    if (include_diaz_hejazi && include_x_only) "DH2020_X",
    if (include_known_bridges) "Oracle_known_bridges",
    if (include_diaz_hejazi && include_oracle_u) "Oracle_DH2020_U")
  available <- c("PDML_minimax_RKHS", "PDML_minimax_RBF", "PDML_minimax_sieve",
    "DH2020_X", "DH2020_proxies", "Oracle_DH2020_U", "Oracle_known_bridges",
    "Conventional_DR_X", "Conventional_DR_proxies", "Oracle_DR_U",
    "Conventional_TMLE_X", "Conventional_TMLE_proxies", "Oracle_TMLE_U")
  if (!is.character(methods) || !length(methods) || anyNA(methods) ||
      any(!methods %in% available) || anyDuplicated(methods))
    stop("methods must be distinct supported estimator names.")
  if (any(c("PDML_minimax_RKHS", "PDML_minimax_RBF") %in% methods) &&
      !main_proximal %in% methods)
    stop("Selected proximal method does not match bridge_kernel.")
  # Explicit selection determines which fits run, not merely which rows print.
  include_oracle_u <- any(c("Oracle_DH2020_U", "Oracle_DR_U", "Oracle_TMLE_U") %in% methods)
  include_known_bridges <- "Oracle_known_bridges" %in% methods
  include_diaz_hejazi <- any(grepl("DH2020", methods, fixed = TRUE))
  include_tmle <- any(grepl("_TMLE_", methods, fixed = TRUE))
  list(outer_folds = outer_folds, inner_folds = inner_folds,
       degree = degree, n_rbf = n_rbf, bandwidth = bandwidth,
       lambda_multipliers = lambda_multipliers, gamma_grid = gamma_grid,
       tune = tune, include_sieve = include_sieve,
       include_x_only = include_x_only, include_oracle_u = include_oracle_u,
       include_known_bridges = include_known_bridges,
       conventional_n_rbf = conventional_n_rbf, include_tmle = include_tmle,
       bridge_kernel = bridge_kernel, include_diaz_hejazi = include_diaz_hejazi,
       methods = methods)
}

resolve_rbf_count <- function(value, n_training) {
  if (identical(value, "auto")) return(as.integer(ceiling(n_training^0.35)))
  if (length(value) != 1 || !is.finite(value) || value < 0 ||
      value != as.integer(value)) stop("n_rbf must be 'auto' or a nonnegative integer.")
  as.integer(value)
}

fit_proximal_fold <- function(train, test, delta, cfg, control,
                              seed = 1L, n_rbf = 0L) {
  if (any(c("U", "eps_X", "eps_M", "eps_Y") %in% names(train)))
    stop("Latent data must be removed before feasible proximal fitting.")
  inner <- balanced_folds(nrow(train), control$inner_folds, seed + 17L)
  lambda_grid <- control$lambda_multipliers / nrow(train)
  scores <- matrix(NA_real_, nrow(test), 3L,
                    dimnames = list(NULL, c("psi", "theta", "mu")))
  scores[, "mu"] <- test$Y
  points <- list(POR = scores, PW = scores)
  diag_rows <- list()
  cv_rows <- list()
  for (j in c("psi", "theta")) {
    hvars <- c("W", "A", if (j == "theta") "M", "X")
    qvars <- c("Z", "A", if (j == "theta") "M", "X")
    # The same H map is used for the outcome bridge and q critic;
    # the same F map is used for the h critic and treatment bridge.
    hm <- fit_feature_map(train, hvars, control$degree, n_rbf,
                          control$bandwidth, seed + 101L, kernel = control$bridge_kernel)
    qm <- fit_feature_map(train, qvars, control$degree, n_rbf,
                          control$bandwidth, seed + 211L, kernel = control$bridge_kernel)
    H <- eval_features(hm, train)
    F <- eval_features(qm, train)
    KH <- policy_features(hm, train, delta, cfg)
    if (control$tune && length(lambda_grid) * length(control$gamma_grid) > 1L) {
      hsel <- tune_minimax_bridge(H, F, train$Y, inner, lambda_grid,
                                  control$gamma_grid)
      qsel <- tune_minimax_treatment(F, H, KH, inner, lambda_grid,
                                     control$gamma_grid)
      hf <- hsel$fit
      qf <- qsel$fit
      for (b in c("h", "q")) {
        cv <- if (b == "h") hsel$cv_table else qsel$cv_table
        cv$target <- j
        cv$bridge <- b
        cv_rows[[length(cv_rows) + 1L]] <- cv
      }
    } else {
      hf <- fit_minimax_bridge(H, F, train$Y, lambda_grid[1L], control$gamma_grid[1L])
      qf <- fit_minimax_treatment(F, H, KH, lambda_grid[1L], control$gamma_grid[1L])
    }
    h <- drop(eval_features(hm, test) %*% hf$coef)
    kh <- drop(policy_features(hm, test, delta, cfg) %*% hf$coef)
    q <- drop(eval_features(qm, test) %*% qf$coef)
    scores[, j] <- kh + q * (test$Y - h)
    points$POR[, j] <- kh
    points$PW[, j] <- q * test$Y
    if (any(!is.finite(scores[, j]))) stop("Nonfinite held-out proximal score.")
    for (b in c("h", "q")) {
      fit <- if (b == "h") hf else qf
      dd <- fit$diagnostics
      diag_rows[[length(diag_rows) + 1L]] <- data.frame(
        target = j, bridge = b, lambda = fit$lambda, gamma = fit$gamma,
        features = length(fit$coef), kernel = control$bridge_kernel,
        landmarks = n_rbf, gaussian_rank = if (b == "h") hm$rbf_rank else qm$rbf_rank,
        condition = dd$condition,
        rank = dd$rank, solve_method = dd$solve_method,
        moment_residual_norm = dd$moment_residual_norm,
        mean_q = mean(q), rms_q = sqrt(mean(q^2)),
        min_q = min(q), max_abs_q = max(abs(q)),
        max_abs_score = max(abs(scores[, j])), stringsAsFactors = FALSE)
    }
  }
  list(scores = scores, point_contributions = points,
       diagnostics = do.call(rbind, diag_rows),
       cv_table = if (length(cv_rows)) do.call(rbind, cv_rows) else data.frame())
}

effect_score_matrix <- function(score) {
  score <- as.matrix(score)
  stopifnot(all(c("psi", "theta", "mu") %in% colnames(score)))
  cbind(score[, c("psi", "theta", "mu"), drop = FALSE],
        PIIE = score[, "psi"] - score[, "theta"],
        PIDE = score[, "theta"] - score[, "mu"],
        PIE = score[, "psi"] - score[, "mu"])
}

inference_from_scores <- function(scores, method) {
  z <- effect_score_matrix(scores)
  if (any(!is.finite(z))) stop("Incomplete or nonfinite cross-fitted scores.")
  n <- nrow(z)
  estimate <- colMeans(z)
  # Manuscript equation (29) uses empirical covariance with divisor n.
  centered <- sweep(z, 2L, estimate, "-")
  se <- sqrt(colMeans(centered^2) / n)
  data.frame(method = method, target = names(estimate), estimate = unname(estimate),
             se = unname(se), lower = unname(estimate - qnorm(0.975) * se),
             upper = unname(estimate + qnorm(0.975) * se),
             inference = TRUE, stringsAsFactors = FALSE)
}

estimate_crossfit <- function(dat, delta = 0.5, cfg = dgp_config(),
                              control = simulation_control(), seed = 1L,
                              retain_scores = FALSE) {
  n <- nrow(dat)
  observed <- dat[, c("X", "Z", "W", "A", "M", "Y"), drop = FALSE]
  folds <- balanced_folds(n, control$outer_folds, seed)
  selected_methods <- control$methods
  if (is.null(selected_methods)) stop("Build the control with simulation_control().")
  selected_tmle <- selected_methods[grepl("_TMLE_", selected_methods, fixed = TRUE)]
  methods <- unique(c(setdiff(selected_methods, c("Oracle_known_bridges", selected_tmle)),
    sub("_TMLE_", "_DR_", selected_tmle, fixed = TRUE)))
  if (control$include_oracle_u && !"U" %in% names(dat))
    stop("The explicitly requested oracle benchmark requires U.")
  all_scores <- setNames(lapply(methods, function(z)
    matrix(NA_real_, n, 3L, dimnames = list(NULL, c("psi", "theta", "mu")))), methods)
  diagnostics <- list()
  cv_tables <- list()
  failures <- list()
  conv_methods <- methods[grepl("_DR_", methods, fixed = TRUE)]
  conv_components <- setNames(lapply(conv_methods, function(method)
    setNames(lapply(c("psi", "theta"), function(j)
      as.data.frame(matrix(NA_real_, n, 4L,
        dimnames = list(NULL, c("m", "km", "r", "kr"))))), c("psi", "theta"))),
    conv_methods)
  conventional_diagnostics <- list()
  targeting_diagnostics <- list()
  elapsed <- system.time({
    for (k in seq_len(control$outer_folds)) {
      it <- which(folds != k)
      iv <- which(folds == k)
      for (method in methods) {
        result <- tryCatch({
          if (startsWith(method, "PDML")) {
            nr <- if (method == "PDML_minimax_sieve") 0L else
              resolve_rbf_count(control$n_rbf, length(it))
            fit_proximal_fold(observed[it, , drop = FALSE], observed[iv, , drop = FALSE],
              delta, cfg, control, seed + k * 1009L, nr)
          } else if (grepl("DH2020", method, fixed = TRUE)) {
            adjust <- switch(method, DH2020_X = "X",
              DH2020_proxies = c("X", "Z", "W"),
              Oracle_DH2020_U = c("X", "Z", "W", "U"))
            source_data <- if (method == "Oracle_DH2020_U") dat else observed
            one <- fit_diaz_hejazi_fold(source_data[it, , drop = FALSE],
              source_data[iv, , drop = FALSE], delta, cfg, adjust = adjust,
              degree = control$degree,
              n_rbf = resolve_rbf_count(control$conventional_n_rbf, length(it)),
              bandwidth = control$bandwidth, outcome_ridge = 0.001 / length(it),
              seed = seed + k * 1009L)
            list(scores = one$scores, conventional_diagnostics = one$diagnostics)
          } else {
            adjust <- switch(method, Conventional_DR_X = "X",
              Conventional_DR_proxies = c("X", "Z", "W"),
              Oracle_DR_U = c("X", "Z", "W", "U"))
            source_data <- if (method == "Oracle_DR_U") dat else observed
            one <- fit_conventional_fold(source_data[it, , drop = FALSE], source_data[iv, , drop = FALSE],
              delta, cfg, adjust = adjust, degree = control$degree,
              n_rbf = resolve_rbf_count(control$conventional_n_rbf, length(it)), bandwidth = control$bandwidth,
              outcome_ridge = 0.001 / length(it), seed = seed + k * 1009L)
            list(scores = one$scores$DR, components = one$components,
                 conventional_diagnostics = one$diagnostics)
          }
        }, error = function(e) e)
        if (inherits(result, "error")) {
          failures[[length(failures) + 1L]] <- data.frame(method = method, fold = k,
            error = conditionMessage(result), stringsAsFactors = FALSE)
          next
        }
        all_scores[[method]][iv, ] <- result$scores[, c("psi", "theta", "mu"), drop = FALSE]
        if (!is.null(result$components)) {
          for (j in c("psi", "theta")) conv_components[[method]][[j]][iv, ] <-
            result$components[[j]][, c("m", "km", "r", "kr")]
        }
        if (!is.null(result$conventional_diagnostics)) {
          cd <- result$conventional_diagnostics
          cd$method <- method; cd$fold <- k
          conventional_diagnostics[[length(conventional_diagnostics) + 1L]] <- cd
        }
        if (!is.null(result$diagnostics)) {
          dd <- result$diagnostics
          dd$method <- method; dd$fold <- k
          diagnostics[[length(diagnostics) + 1L]] <- dd
        }
        if (!is.null(result$cv_table) && nrow(result$cv_table)) {
          cc <- result$cv_table
          cc$method <- method; cc$fold <- k
          cv_tables[[length(cv_tables) + 1L]] <- cc
        }
      }
    }
  })[["elapsed"]]
  if (length(selected_tmle)) for (method in sub("_TMLE_", "_DR_", selected_tmle, fixed = TRUE)) {
    tmle_name <- sub("_DR_", "_TMLE_", method, fixed = TRUE)
    targeted <- tryCatch(target_conventional_cv(conv_components[[method]], observed$Y),
                          error = function(e) e)
    if (inherits(targeted, "error")) {
      all_scores[[tmle_name]] <- matrix(NA_real_, n, 3L,
        dimnames = list(NULL, c("psi", "theta", "mu")))
      failures[[length(failures) + 1L]] <- data.frame(method = tmle_name, fold = 0L,
        error = conditionMessage(targeted), stringsAsFactors = FALSE)
    } else {
      all_scores[[tmle_name]] <- targeted$scores
      td <- targeted$diagnostics
      td$method <- tmle_name
      targeting_diagnostics[[length(targeting_diagnostics) + 1L]] <- td
    }
  }
  if (control$include_known_bridges) {
    all_scores$Oracle_known_bridges <- oracle_scores(observed, delta, cfg)[,
      c("psi", "theta", "mu"), drop = FALSE]
  }
  all_scores <- all_scores[selected_methods]
  table <- lapply(names(all_scores), function(method) {
    if (any(!is.finite(all_scores[[method]]))) {
      return(data.frame(method = method,
        target = c("psi", "theta", "mu", "PIIE", "PIDE", "PIE"),
        estimate = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_,
        inference = TRUE, stringsAsFactors = FALSE))
    }
    inference_from_scores(all_scores[[method]], method)
  })
  list(estimates = do.call(rbind, table),
       diagnostics = if (length(diagnostics)) do.call(rbind, diagnostics) else data.frame(),
       cv_table = if (length(cv_tables)) do.call(rbind, cv_tables) else data.frame(),
       failures = if (length(failures)) do.call(rbind, failures) else data.frame(),
       conventional_diagnostics = if (length(conventional_diagnostics))
         do.call(rbind, conventional_diagnostics) else data.frame(),
       targeting_diagnostics = if (length(targeting_diagnostics))
         do.call(rbind, targeting_diagnostics) else data.frame(),
       elapsed_seconds = elapsed, folds = folds,
       scores = if (retain_scores) all_scores else NULL)
}
