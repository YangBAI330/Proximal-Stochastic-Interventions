run_feature_tests <- function(project_dir) {
  source(file.path(project_dir, "R", "dgp.R"), local = environment())
  source(file.path(project_dir, "R", "features.R"), local = environment())
  cfg <- dgp_config()
  dat <- simulate_stochastic_dgp(120, cfg, seed = 449)
  for (kernel in c("nystrom", "feature")) for (degree in c(0L, 2L, 4L)) {
    fm <- fit_feature_map(dat[1:100, ], c("W", "A", "M", "X"),
                          degree, n_rbf = 5L, seed = 3L, kernel = kernel)
    te <- dat[101:105, ]
    stopifnot(max(abs(policy_features(fm, te, 0, cfg) - eval_features(fm, te))) < 1e-12)
    exact <- policy_features(fm, te, 0.5, cfg)
    kp <- policy_parameters(te, 0.5, cfg)
    for (i in seq_len(nrow(te))) {
      for (j in c(1L, 2L, ncol(exact) - 2L, ncol(exact))) {
        numeric <- integrate(function(a) {
          tmp <- te[rep(i, length(a)), , drop = FALSE]
          tmp$A <- a
          eval_features(fm, tmp)[, j] * dnorm(a, kp$mean[i], kp$sd)
        }, kp$mean[i] - 10 * kp$sd, kp$mean[i] + 10 * kp$sd,
        rel.tol = 1e-9)$value
        stopifnot(abs(exact[i, j] - numeric) < 1e-7)
      }
    }
  }
  # A map does not update its training transformations when evaluating new data.
  fm <- fit_feature_map(dat[1:100, ], c("W", "A", "X"), 2, 3, seed = 17)
  before <- serialize(fm, NULL)
  invisible(eval_features(fm, dat[101:120, ]))
  stopifnot(identical(before, serialize(fm, NULL)))
  # Independent RKHS identities: whitened feature inner products equal the
  # Nyström kernel, and coefficient Euclidean norm equals c' K_CC c.
  fm <- fit_feature_map(dat[1:100, ], c("W", "A", "X"),
                        degree = 0, n_rbf = 7L, seed = 31)
  z <- feature_input(fm, dat[101:120, ])
  kcc <- gaussian_kernel_matrix(fm$centers, fm$centers, fm$bandwidth)
  kxc <- gaussian_kernel_matrix(z, fm$centers, fm$bandwidth)
  phi <- eval_features(fm, dat[101:120, ])[, -1L, drop = FALSE]
  kernel_reference <- kxc %*% solve(kcc, t(kxc))
  stopifnot(max(abs(tcrossprod(phi) - kernel_reference)) < 1e-9)
  beta <- seq_len(fm$rbf_rank) / fm$rbf_rank
  sections <- drop(fm$rbf_transform %*% beta)
  stopifnot(abs(sum(beta^2) - drop(crossprod(sections, kcc %*% sections))) < 1e-9,
            max(abs(phi %*% beta - kxc %*% sections)) < 1e-10)
  # All training points as landmarks reproduce the full Gaussian Gram matrix.
  small <- dat[1:14, ]
  full <- fit_feature_map(small, c("A", "X"), degree = 0L, n_rbf = nrow(small), seed = 2)
  full_features <- eval_features(full, small)[, -1L, drop = FALSE]
  scaled <- feature_input(full, small)
  stopifnot(max(abs(tcrossprod(full_features) -
                     gaussian_kernel_matrix(scaled, scaled, full$bandwidth))) < 1e-8)
  # Duplicate landmarks are handled by explicit spectral truncation, without
  # a silent ridge that would alter the stated RKHS geometry.
  duplicate <- dat[rep(1:3, each = 4L), ]
  singular <- fit_feature_map(duplicate, c("A", "X"), degree = 0L,
                              n_rbf = nrow(duplicate), seed = 9)
  stopifnot(singular$rbf_rank == 3L,
            singular$rbf_rank < singular$n_rbf,
            all(is.finite(eval_features(singular, duplicate))),
            ncol(eval_features(singular, duplicate)) == 1L + singular$rbf_rank)
  # The historical az=0 reference stays stable; the current az=.3 DGP is
  # checked independently by population quadrature in test_dgp.R.
  tr <- truth_stochastic_dgp(.5, dgp_config(az = 0, xu = 0, m_sin_x = 0))
  stopifnot(abs(tr['PIIE'] - .113549444719502) < 1e-10,
            abs(tr['PIDE'] - .147991221617097) < 1e-10,
            abs(tr['PIE'] - tr['PIIE'] - tr['PIDE']) < 1e-12,
            abs(truth_stochastic_dgp(.5, dgp_config(am = 0, rho = 1, m_sin_a = 0))['PIIE']) < 1e-12)
  cat("Feature tests passed: RKHS geometry, full/duplicate landmarks,",
      "and independent policy quadrature for both kernels.\n")
  invisible(TRUE)
}
