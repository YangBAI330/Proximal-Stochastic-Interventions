run_method_selection_tests <- function(project_dir) {
  source(file.path(project_dir, "load_all.R"))
  chosen <- c("PDML_minimax_RKHS", "DH2020_X", "Oracle_known_bridges", "Oracle_DH2020_U")
  ctrl <- simulation_control(outer_folds = 2L, inner_folds = 2L,
    n_rbf = 2L, conventional_n_rbf = 2L, lambda_multipliers = .001)
  stopifnot(identical(ctrl$methods, chosen),
    identical(simulation_method_names(ctrl), chosen),
    ctrl$include_oracle_u, !ctrl$include_tmle)
  cfg <- simulation_scenarios("dh_aligned")[[1L]]
  dat <- simulate_stochastic_dgp(120L, cfg, seed = 1345L, include_latent = TRUE)
  # Forbidden estimators must not run even when their old helper functions exist.
  saved_conventional <- fit_conventional_fold
  saved_targeting <- target_conventional_cv
  saved_dh <- fit_diaz_hejazi_fold
  called_adjustments <- character()
  assign("fit_conventional_fold", function(...) stop("Unused conventional fit ran"),
    envir = .GlobalEnv)
  assign("target_conventional_cv", function(...) stop("Unused TMLE fit ran"),
    envir = .GlobalEnv)
  assign("fit_diaz_hejazi_fold", function(..., adjust) {
    called_adjustments <<- c(called_adjustments, paste(adjust, collapse = ","))
    saved_dh(..., adjust = adjust)
  }, envir = .GlobalEnv)
  on.exit({
    assign("fit_conventional_fold", saved_conventional, envir = .GlobalEnv)
    assign("target_conventional_cv", saved_targeting, envir = .GlobalEnv)
    assign("fit_diaz_hejazi_fold", saved_dh, envir = .GlobalEnv)
  }, add = TRUE)
  fit <- estimate_crossfit(dat, .5, cfg, ctrl, seed = 238L, retain_scores = TRUE)
  stopifnot(identical(unique(fit$estimates$method), chosen), nrow(fit$estimates) == 24L,
    nrow(fit$failures) == 0L, nrow(fit$targeting_diagnostics) == 0L,
    identical(unique(fit$diagnostics$method), "PDML_minimax_RKHS"),
    length(called_adjustments) == 4L,
    identical(sort(unique(called_adjustments)), c("X", "X,Z,W,U")))
  known <- oracle_scores(dat, .5, cfg)[, c("psi", "theta", "mu")]
  stopifnot(identical(fit$scores$Oracle_known_bridges, known))
  diagnostics <- simulation_policy_diagnostics(list(dh_aligned = cfg), .5, ctrl)
  stopifnot(setequal(unique(diagnostics$method),
    c("Proximal_treatment_bridge", "DH2020_X", "Oracle_DH2020_U")))
  observed_ctrl <- simulation_control(methods = c("PDML_minimax_RKHS", "DH2020_X"))
  stopifnot(!observed_ctrl$include_oracle_u, !observed_ctrl$include_known_bridges)
  stopifnot(inherits(try(simulation_control(methods = "unknown"), silent = TRUE), "try-error"))
  cat("Explicit method selection and exclusion of unused fitting tests passed.\n")
}
