#!/usr/bin/env Rscript
args0 <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args0[grepl("^--file=", args0)])
root <- if (length(script)) dirname(dirname(normalizePath(script[1L]))) else getwd()
for (name in c("features", "minimax", "conventional", "diaz_hejazi", "dgp", "runner", "method_selection", "reporting", "residual_plot", "simulation")) {
  source(file.path(root, "tests", paste0("test_", name, ".R")))
  get(paste0("run_", if (name == "features") "feature" else name, "_tests"))(root)
}
source(file.path(root, "load_all.R"))
cfg <- dgp_config()
dat <- simulate_stochastic_dgp(240, cfg, seed = 123, include_latent = TRUE)
ctrl <- simulation_control(outer_folds = 3L, inner_folds = 2L,
                            n_rbf = 3L, conventional_n_rbf = 3L,
                            lambda_multipliers = c(.001, .1), include_oracle_u = FALSE)
fit <- estimate_crossfit(dat, .5, cfg, ctrl, seed = 321, retain_scores = TRUE)
stopifnot(nrow(fit$failures) == 0L, all(is.finite(fit$estimates$se)))
dat$U <- 1e6 + dat$U
dat$eps_X <- 1e6 + dat$eps_X
dat$eps_M <- -1e6
dat$eps_Y <- 1e6
same <- estimate_crossfit(dat, .5, cfg, ctrl, seed = 321, retain_scores = TRUE)
stopifnot(identical(fit$estimates, same$estimates))
for (score in fit$scores) {
  e <- effect_score_matrix(score)
  stopifnot(max(abs(e[, 'PIE'] - e[, 'PIIE'] - e[, 'PIDE'])) < 1e-12)
}
identity <- estimate_crossfit(dat, 0, cfg, ctrl, seed = 321, retain_scores = TRUE)
for (method in names(identity$scores)[!grepl("DH2020", names(identity$scores), fixed = TRUE)]) {
  score <- identity$scores[[method]]
  stopifnot(max(abs(effect_score_matrix(score)[, c('PIIE', 'PIDE', 'PIE')])) < 1e-7)
}
# Match the manuscript's empirical covariance, retaining cross-target covariance.
sc <- fit$scores$PDML_minimax_RKHS
effects <- effect_score_matrix(sc)
centered <- sweep(effects, 2L, colMeans(effects), "-")
reported <- fit$estimates[fit$estimates$method == "PDML_minimax_RKHS", ]
stopifnot(max(abs(reported$se - sqrt(colMeans(centered^2) / nrow(sc)))) < 1e-12)
# A fit failure is retained, not silently removed from coverage denominators.
raw <- data.frame(scenario = 'test', n = 100, delta = .5, method = 'test',
  target = 'PIIE', truth = 0, valid = c(TRUE, FALSE), covered = c(TRUE, NA),
  estimate = c(0, NA), error = c(0, NA), se = c(1, NA), lower = c(-2, NA),
  upper = c(2, NA), ci_length = c(4, NA), replication_seconds = c(1, 1))
sm <- summarize_simulations(raw)
stopifnot(sm$failed_replications == 1, sm$replications == 2,
          sm$coverage == 1, sm$coverage_failures_as_misses == .5)
cat("Cross-fitting, no-leakage, covariance, and failure-accounting tests passed.\n")
