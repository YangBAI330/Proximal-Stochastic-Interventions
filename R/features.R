# Polynomial plus Gaussian RKHS features.
# Every location, scale, and center is learned from outer-training data only.
# Gaussian intervention expectations are exact, including for RBF features.
# The default Nyström features k(x,C) K_CC^{-1/2} preserve the Gaussian
# RKHS norm on the landmark span. The optional legacy 'feature' kernel uses
# standardized raw Gaussian sections and defines a DIFFERENT finite-rank RKHS.

with_local_seed <- function(seed, expr) {
  if (is.null(seed)) return(force(expr))
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

balanced_folds <- function(n, folds = 5L, seed = 1L) {
  stopifnot(n >= folds, folds >= 2L)
  with_local_seed(seed, sample(rep(seq_len(folds), length.out = n)))
}

monomial_exponents <- function(p, degree) {
  stopifnot(p >= 1, degree >= 0, degree <= 4,
            degree == as.integer(degree))
  if (degree == 0L) return(matrix(0L, 1L, p))
  recur <- function(k, total) {
    if (k == 1L) return(matrix(total, nrow = 1L))
    do.call(rbind, lapply(0:total, function(first) {
      cbind(first, recur(k - 1L, total - first))
    }))
  }
  ans <- do.call(rbind, lapply(0:degree, function(d) recur(p, d)))
  storage.mode(ans) <- "integer"
  ans
}

gaussian_kernel_matrix <- function(x, centers, bandwidth) {
  distances <- outer(rowSums(x^2), rowSums(centers^2), "+") -
    2 * tcrossprod(x, centers)
  exp(-pmax(distances, 0) / (2 * bandwidth^2))
}

feature_input <- function(map, dat) {
  if (!all(map$vars %in% names(dat))) stop("Missing feature variables.")
  raw <- as.matrix(dat[, map$vars, drop = FALSE])
  storage.mode(raw) <- "double"
  if (any(!is.finite(raw))) stop("Nonfinite feature input.")
  sweep(sweep(raw, 2L, map$input_center, "-"), 2L, map$input_scale, "/")
}

raw_features <- function(map, z, a_mean = NULL, a_variance = 0) {
  n <- nrow(z)
  a_col <- match("A", map$vars)
  if (!is.null(a_mean) && is.na(a_col)) stop("Policy map must include A.")
  moment <- NULL
  if (!is.null(a_mean)) {
    moment <- vector("list", map$degree + 1L)
    moment[[1L]] <- rep(1, n)
    if (map$degree >= 1L) moment[[2L]] <- a_mean
    if (map$degree >= 2L) for (k in 2:map$degree) {
      moment[[k + 1L]] <- a_mean * moment[[k]] +
        (k - 1L) * a_variance * moment[[k - 1L]]
    }
  }
  poly <- matrix(1, n, nrow(map$exponents))
  for (j in seq_len(nrow(map$exponents))) {
    powers <- map$exponents[j, ]
    for (k in which(powers > 0L)) {
      v <- if (!is.null(a_mean) && k == a_col) moment[[powers[k] + 1L]]
           else z[, k]^powers[k]
      poly[, j] <- poly[, j] * v
    }
  }
  if (map$n_rbf == 0L) return(poly)
  if (is.null(a_mean)) {
    rbf <- gaussian_kernel_matrix(z, map$centers, map$bandwidth)
  } else {
    other <- setdiff(seq_along(map$vars), a_col)
    rest <- if (length(other)) {
      zr <- z[, other, drop = FALSE]
      cr <- map$centers[, other, drop = FALSE]
      outer(rowSums(zr^2), rowSums(cr^2), "+") - 2 * tcrossprod(zr, cr)
    } else matrix(0, n, map$n_rbf)
    shifted <- outer(a_mean, map$centers[, a_col], "-")^2
    b2 <- map$bandwidth^2
    rbf <- sqrt(b2 / (b2 + a_variance)) *
      exp(-pmax(rest, 0) / (2 * b2) - shifted / (2 * (b2 + a_variance)))
  }
  cbind(poly, rbf)
}

# This linear transformation also applies to exact integrals of raw features.
# Keeping it here lets other interventions supply their own raw expectations.
transform_raw_features <- function(map, raw) {
  if (!identical(map$kernel, "nystrom") || map$n_rbf == 0L) return(raw)
  polynomial_columns <- seq_len(nrow(map$exponents))
  gaussian_columns <- nrow(map$exponents) + seq_len(map$n_rbf)
  cbind(raw[, polynomial_columns, drop = FALSE],
        raw[, gaussian_columns, drop = FALSE] %*% map$rbf_transform)
}

fit_feature_map <- function(dat, vars, degree = 2L, n_rbf = 0L,
                            bandwidth = 1.5, seed = NULL,
                            kernel = c("nystrom", "feature"),
                            nystrom_tolerance = 1e-10) {
  kernel <- match.arg(kernel)
  stopifnot(length(vars) >= 1L, !anyDuplicated(vars), bandwidth > 0,
            n_rbf >= 0L, n_rbf == as.integer(n_rbf),
            length(nystrom_tolerance) == 1L,
            is.finite(nystrom_tolerance), nystrom_tolerance > 0,
            nystrom_tolerance < 1)
  if (!all(vars %in% names(dat))) stop("Missing training feature variables.")
  raw <- as.matrix(dat[, vars, drop = FALSE])
  storage.mode(raw) <- "double"
  if (any(!is.finite(raw))) stop("Nonfinite training feature input.")
  center <- colMeans(raw)
  scale <- apply(raw, 2L, sd)
  scale[!is.finite(scale) | scale < 1e-8] <- 1
  map <- list(vars = vars, degree = as.integer(degree),
              input_center = center, input_scale = scale,
              exponents = monomial_exponents(length(vars), degree),
              n_rbf = min(as.integer(n_rbf), nrow(dat)), bandwidth = bandwidth,
              kernel = kernel, nystrom_tolerance = nystrom_tolerance)
  z <- feature_input(map, dat)
  if (map$n_rbf) {
    indices <- with_local_seed(seed, sample.int(nrow(dat), map$n_rbf))
    map$landmark_indices <- indices
    map$centers <- z[indices, , drop = FALSE]
    if (kernel == "nystrom") {
      center_gram <- gaussian_kernel_matrix(map$centers, map$centers, bandwidth)
      ee <- eigen(center_gram, symmetric = TRUE)
      threshold <- nystrom_tolerance * max(ee$values)
      keep <- ee$values > threshold
      if (!any(keep)) stop("Gaussian landmark Gram matrix has numerical rank zero.")
      map$rbf_transform <- sweep(ee$vectors[, keep, drop = FALSE],
                                2L, sqrt(ee$values[keep]), "/")
      map$rbf_rank <- sum(keep)
      map$landmark_eigenvalues <- ee$values
      map$landmark_threshold <- threshold
    } else map$rbf_rank <- map$n_rbf
  } else {
    map$centers <- matrix(numeric(), 0L, length(vars))
    map$landmark_indices <- integer()
    map$rbf_rank <- 0L
  }
  f <- transform_raw_features(map, raw_features(map, z))
  map$output_center <- colMeans(f)
  map$output_center[1L] <- 0
  fs <- sweep(f, 2L, map$output_center, "-")
  map$output_scale <- sqrt(colMeans(fs^2))
  map$output_scale[map$output_scale < 1e-8] <- 1
  map$output_scale[1L] <- 1
  if (kernel == "nystrom" && map$rbf_rank) {
    gaussian_columns <- nrow(map$exponents) + seq_len(map$rbf_rank)
    # Rescaling the whitened coordinates would change the Gaussian RKHS
    # norm. Standardization is restricted to the polynomial kernel block.
    map$output_center[gaussian_columns] <- 0
    map$output_scale[gaussian_columns] <- 1
  }
  map$n_features <- ncol(f)
  map$feature_names <- c(paste0("poly", seq_len(nrow(map$exponents))),
                         if (map$rbf_rank) paste0("rbf", seq_len(map$rbf_rank)))
  map$rkhs_description <- if (kernel == "nystrom") {
    "Standardized polynomial kernel plus Gaussian RKHS landmark subspace"
  } else "Standardized polynomial and raw-Gaussian finite-feature kernel"
  class(map) <- "stochastic_feature_map"
  map
}

standardize_features <- function(map, raw) {
  raw <- transform_raw_features(map, raw)
  ans <- sweep(sweep(raw, 2L, map$output_center, "-"),
               2L, map$output_scale, "/")
  colnames(ans) <- map$feature_names
  ans
}

eval_features <- function(map, dat) {
  standardize_features(map, raw_features(map, feature_input(map, dat)))
}

policy_features <- function(map, dat, delta, cfg) {
  kp <- policy_parameters(dat, delta, cfg)
  a_col <- match("A", map$vars)
  if (is.na(a_col)) stop("The policy feature map must include A.")
  m <- (kp$mean - map$input_center[a_col]) / map$input_scale[a_col]
  v <- kp$variance / map$input_scale[a_col]^2
  standardize_features(map, raw_features(map, feature_input(map, dat), m, v))
}
