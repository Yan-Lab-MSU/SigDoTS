
# SigDoTS core functions: the single-domain null model of a test.
# ---------------------------------------------------------------------------
# At a node of the tree, the null model for the node's n spots x p genes is matrix normal,
#   X ~ MN(1 mu', Sigma_s, Sigma_g),   Sigma_s = K(ell)  (+ nugget on the diagonal),
# with K the Matern 3/2 correlation of the distances between spots.
#
# Spatial covariance. Sigma_s is specified, not estimated: ell is the median distance from a
# spot of the node to its k-th nearest spot of the node (k = 5 by default), so the correlation
# reaches the adjacent spots only.
#
# Gene covariance (spiked_cov_est_from_whitened()). The data are centred at the node's mean and
# whitened with Sigma_s^-1/2; Sigma_g is estimated from the whitened rows as a spiked
# covariance: a few leading eigenvectors plus equal variance in all other directions.
#
# Spatial backends (build_exact_spatial_backend(), build_vecchia_spatial_backend()). The exact
# backend takes the Cholesky factor of the full n x n matrix; the Vecchia backend (GpGp) keeps
# a sparse inverse Cholesky factor built from each spot's nearest neighbours in a max-min
# ordering.
# ---------------------------------------------------------------------------
# Evaluate expr under a fixed seed, then restore the caller's RNG state.
.with_local_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  expr
}

# Deterministic starting vector for irlba, so the partial SVD never draws from the global RNG
# stream (null replicates are seeded per replicate).
.irlba_start <- function(p) {
  v <- cos(seq_len(p) * 0.7071) + 0.1
  v / sqrt(sum(v^2))
}

# -------------------------------
# Utility: Cluster Index (CI)
# -------------------------------
cluster_index <- function(Z, labels) {
  # Z: n x p feature matrix on which clustering was performed (e.g., PCA dims)
  # labels: integer or factor vector length n
  stopifnot(nrow(Z) == length(labels))
  labels <- as.factor(labels)
  n <- nrow(Z)
  mu <- colMeans(Z)
  tss <- sum(rowSums( (Z - matrix(mu, n, ncol(Z), byrow = TRUE))^2 ))
  wss <- 0
  for (lev in levels(labels)) {
    idx <- which(labels == lev)
    if (length(idx) > 0) {
      mu_k <- colMeans(Z[idx, , drop = FALSE])
      wss <- wss + sum(rowSums( (Z[idx, , drop = FALSE] - matrix(mu_k, length(idx), ncol(Z), byrow = TRUE))^2 ))
    }
  }
  ci <- wss / tss
  return(ci)
}

matern32_kernel <- function(coords, ell) {
  # Matérn 3/2 with unit marginal variance
  D <- as.matrix(dist(coords))
  sqrt3 <- sqrt(3)
  R <- (1 + sqrt3 * D / ell) * exp(-sqrt3 * D / ell)
  diag(R) <- 1
  return(R)
}

# The length scale of a test: the median, over the node's spots, of the distance to the k-th
# nearest spot of the node (k = 5 by default: the adjacent spots).
median_knn_distance <- function(coords, k = 5L) {
  n <- nrow(coords)
  k_eff <- min(as.integer(k), n - 1L)
  nn <- RANN::nn2(coords, k = k_eff + 1L)
  stats::median(nn$nn.dists[, k_eff + 1L])
}

# ---- Spatial covariance backends -------------------------------------------
# The full matrix when it fits in memory; the Vecchia approximation otherwise.

estimate_exact_peak_gib <- function(n, dense_matrix_copies = 5) {
  n <- as.double(n)
  bytes_dist <- 8 * n * (n - 1) / 2
  bytes_dense <- as.double(dense_matrix_copies) * 8 * n * n
  (bytes_dist + bytes_dense) / 1024^3
}

is_known_dense_failure_warning <- function(message) {
  grepl(
    paste(
      c(
        "integer overflow",
        "cannot allocate",
        "allocation",
        "size \\* size",
        "must be a finite number",
        "long vectors not supported"
      ),
      collapse = "|"
    ),
    message,
    ignore.case = TRUE
  )
}

new_spatial_backend_failure <- function(message) {
  structure(
    list(message = message, call = NULL),
    class = c("spatial_backend_failure", "error", "condition")
  )
}

build_exact_spatial_backend <- function(coords, ell, nugget = 0) {
  coords <- as.matrix(coords)
  kernel <- "matern32"
  stopifnot(
    ncol(coords) >= 2L,
    all(is.finite(coords)),
    is.finite(ell),
    ell > 0,
    is.finite(nugget),
    nugget >= 0
  )

  K <- matern32_kernel(coords, ell)
  diag(K) <- diag(K) + nugget
  # K = R'R with R upper triangular. Simulation uses R'E and whitening uses R^{-T}X.
  # R^{-T} = Q Sigma_s^{-1/2} for an orthogonal Q, so the whitened matrix's singular values and
  # right singular vectors (all the spiked fit uses) equal those of Sigma_s^{-1/2}X. If K is not
  # numerically positive definite, the eigendecomposition below is used instead.
  R <- tryCatch(chol(K), error = function(e) NULL)
  if (!is.null(R)) {
    n_k <- nrow(K)
    rm(K)
    Rtr <- Matrix::triu(Matrix::Matrix(R, sparse = FALSE))
    rm(R)
    return(structure(
      list(
        type = "dense_chol",
        n = n_k,
        ell = ell,
        nugget = nugget,
        kernel = kernel,
        R = Rtr,
        selection = list(
          requested = "exact",
          selected = "dense_chol",
          fallback = FALSE,
          reason = NULL,
          estimated_exact_peak_gib = estimate_exact_peak_gib(n_k)
        )
      ),
      class = "spatial_backend"
    ))
  }
  ee <- eigen(K, symmetric = TRUE)
  tol <- max(dim(K)) * .Machine$double.eps * max(abs(ee$values), 1)
  if (any(!is.finite(ee$values)) || min(ee$values) < -tol) {
    stop("Exact spatial covariance is not numerically positive semidefinite.")
  }
  lambda <- pmax(ee$values, tol)
  structure(
    list(
      type = "dense_exact",
      n = nrow(coords),
      ell = ell,
      nugget = nugget,
      kernel = kernel,
      U = ee$vectors,
      lambda = lambda,
      selection = list(
        requested = "exact",
        selected = "dense_exact",
        fallback = FALSE,
        reason = NULL,
        estimated_exact_peak_gib = estimate_exact_peak_gib(nrow(coords))
      )
    ),
    class = "spatial_backend"
  )
}

build_vecchia_spatial_backend <- function(coords, ell, nugget = 0,
                                          n_neighbors = 60L) {
  # The session's thread settings are left as they are. GpGp is an import of the package.
  coords <- as.matrix(coords)
  kernel <- "matern32"
  stopifnot(
    ncol(coords) >= 2L,
    all(is.finite(coords)),
    is.finite(ell),
    ell > 0,
    is.finite(nugget),
    nugget >= 0,
    length(n_neighbors) == 1L,
    is.finite(n_neighbors),
    n_neighbors >= 1L
  )

  n <- nrow(coords)
  if (n < 2L) stop("Vecchia backend requires at least two spatial locations.")
  n_neighbors <- min(as.integer(n_neighbors), n - 1L)

  covparms <- c(variance = 1, range = ell / sqrt(3), nugget = nugget)
  build_parts <- function() {
    ord <- GpGp::order_maxmin(coords)
    coords_ord <- coords[ord, , drop = FALSE]
    NNarray <- GpGp::find_ordered_nn(coords_ord, m = n_neighbors)
    Linv <- GpGp::vecchia_Linv(
      covparms = covparms,
      covfun_name = "matern15_isotropic",
      locs = coords_ord,
      NNarray = NNarray
    )
    list(ord = ord, coords_ord = coords_ord, NNarray = NNarray, Linv = Linv)
  }
  # GpGp's ordering and neighbour search draw random numbers. They run under a fixed local
  # seed, and the caller's RNG state is restored, so the same node always gets the same
  # approximation, whatever was drawn before its fit and however many cores are used.
  parts <- .with_local_seed(20261118L, build_parts())
  ord <- parts$ord
  inv_ord <- order(ord)
  coords_ord <- parts$coords_ord
  NNarray <- parts$NNarray
  Linv <- parts$Linv
  if (any(!is.finite(Linv))) {
    stop("GpGp returned non-finite inverse-Cholesky entries.")
  }

  # The inverse Cholesky factor as one sparse lower-triangular matrix (row i holds
  # Linv[i, j] at column NNarray[i, j]), so whitening is one sparse multiply and simulation
  # one sparse triangular solve over all genes.
  ok <- !is.na(NNarray)
  Li <- Matrix::tril(Matrix::sparseMatrix(
    i = row(NNarray)[ok], j = NNarray[ok], x = Linv[ok], dims = c(n, n)
  ))

  structure(
    list(
      type = "vecchia",
      n = n,
      ell = ell,
      nugget = nugget,
      kernel = kernel,
      n_neighbors = n_neighbors,
      order = ord,
      inverse_order = inv_ord,
      coords_ordered = coords_ord,
      NNarray = NNarray,
      Linv = Linv,
      Li = Li,
      covparms = covparms,
      covfun_name = "matern15_isotropic",
      GpGp_version = as.character(utils::packageVersion("GpGp")),
      selection = list(
        requested = "vecchia",
        selected = "vecchia",
        fallback = FALSE,
        reason = NULL,
        estimated_exact_peak_gib = estimate_exact_peak_gib(n)
      )
    ),
    class = "spatial_backend"
  )
}

build_spatial_backend_auto <- function(coords, ell, nugget = 0,
                                       max_exact_peak_gib = 16,
                                       vecchia_neighbors = 60L,
                                       force_method = c("auto", "exact", "vecchia")) {
  # "auto": the full matrix when its estimated peak memory is at most `max_exact_peak_gib`,
  # the Vecchia approximation otherwise, and also when the full-matrix computation fails.
  # "exact" above the limit stops; the message names the options of sigdots().
  coords <- as.matrix(coords)
  force_method <- match.arg(force_method)
  n <- nrow(coords)
  preflight_reasons <- character(0)

  estimated_gib <- estimate_exact_peak_gib(n)
  if (!is.finite(estimated_gib) || estimated_gib > max_exact_peak_gib) {
    preflight_reasons <- c(
      preflight_reasons,
      sprintf("estimated exact peak memory %.2f GiB exceeds limit %.2f GiB",
              estimated_gib, max_exact_peak_gib)
    )
  }

  if (force_method == "vecchia") {
    preflight_reasons <- c(preflight_reasons, "Vecchia backend explicitly requested")
  }

  exact_allowed <- force_method != "vecchia" && length(preflight_reasons) == 0L
  if (force_method == "exact" && !exact_allowed) {
    stop(sprintf(paste0(
      "spatial_method = \"exact\" would need about %.2f GiB of memory at a test on %d spots, more than ",
      "max_exact_memory_gib = %g. Use spatial_method = \"auto\" or \"vecchia\", or, if the machine has the ",
      "memory, raise it with control = sigdots_control(max_exact_memory_gib = ...)."),
      estimated_gib, n, max_exact_peak_gib), call. = FALSE)
  }

  if (exact_allowed) {
    exact_result <- tryCatch(
      withCallingHandlers(
        build_exact_spatial_backend(
          coords = coords,
          ell = ell,
          nugget = nugget
        ),
        warning = function(w) {
          msg <- conditionMessage(w)
          if (is_known_dense_failure_warning(msg)) {
            stop(new_spatial_backend_failure(msg))
          }
        }
      ),
      error = function(e) e
    )
    if (!inherits(exact_result, "error")) {
      exact_result$selection <- list(
        requested = force_method,
        selected = exact_result$type,
        fallback = FALSE,
        reason = NULL,
        estimated_exact_peak_gib = estimated_gib
      )
      return(exact_result)
    }
    if (force_method == "exact") {
      stop("Exact backend failed and fallback was disabled: ",
           conditionMessage(exact_result))
    }
    preflight_reasons <- c(
      preflight_reasons,
      paste0("exact backend raised: ", conditionMessage(exact_result))
    )
  }

  vecchia_result <- build_vecchia_spatial_backend(
    coords = coords,
    ell = ell,
    nugget = nugget,
    n_neighbors = vecchia_neighbors
  )
  used_fallback <- identical(force_method, "auto")
  vecchia_result$selection <- list(
    requested = force_method,
    selected = "vecchia",
    fallback = used_fallback,
    reason = if (used_fallback) {
      paste(preflight_reasons, collapse = "; ")
    } else {
      NULL
    },
    estimated_exact_peak_gib = estimated_gib
  )
  vecchia_result
}

spatial_whiten_dense <- function(backend, X) {
  stopifnot(nrow(X) == backend$n)
  UtX <- crossprod(backend$U, X)
  scaled <- sweep(UtX, MARGIN = 1L, STATS = sqrt(backend$lambda), FUN = "/")
  backend$U %*% scaled
}

spatial_correlate_dense <- function(backend, E) {
  stopifnot(nrow(E) == backend$n)
  scaled <- sweep(crossprod(backend$U, E),
                  MARGIN = 1L, STATS = sqrt(backend$lambda), FUN = "*")
  backend$U %*% scaled
}

spatial_whiten_chol <- function(backend, X) {
  stopifnot(nrow(X) == backend$n)
  # R' Y = X  ->  Y = R^{-T} X (one triangular solve over all columns)
  as.matrix(Matrix::solve(Matrix::t(backend$R), as.matrix(X)))
}

spatial_correlate_chol <- function(backend, E) {
  stopifnot(nrow(E) == backend$n)
  # R'E has covariance R'R = K for every column (one triangular multiply)
  as.matrix(Matrix::crossprod(backend$R, as.matrix(E)))
}

spatial_whiten_vecchia <- function(backend, X) {
  stopifnot(nrow(X) == backend$n)
  X_ord <- X[backend$order, , drop = FALSE]
  Y_ord <- as.matrix(backend$Li %*% X_ord)
  dimnames(Y_ord) <- dimnames(X_ord)
  Y_ord[backend$inverse_order, , drop = FALSE]
}

spatial_correlate_vecchia <- function(backend, E) {
  stopifnot(nrow(E) == backend$n)
  E_ord <- E[backend$order, , drop = FALSE]
  Z_ord <- as.matrix(Matrix::solve(backend$Li, as.matrix(E_ord)))
  dimnames(Z_ord) <- dimnames(E_ord)
  Z_ord[backend$inverse_order, , drop = FALSE]
}

spatial_whiten <- function(backend, X) {
  switch(
    backend$type,
    dense_exact = spatial_whiten_dense(backend, X),
    dense_chol = spatial_whiten_chol(backend, X),
    vecchia = spatial_whiten_vecchia(backend, X),
    stop("Unknown spatial backend type: ", backend$type)
  )
}

spatial_correlate <- function(backend, E) {
  switch(
    backend$type,
    dense_exact = spatial_correlate_dense(backend, E),
    dense_chol = spatial_correlate_chol(backend, E),
    vecchia = spatial_correlate_vecchia(backend, E),
    stop("Unknown spatial backend type: ", backend$type)
  )
}

# Gene-side (feature) covariance from the whitened node data: SigClust-style spiked model.
spiked_cov_est_from_whitened <- function(
  Xw,
  mu,
  r_cap = 80,
  ridge = 1e-6,
  max_iter = 50,
  tol = 1e-6,
  eps = 1e-12,
  return_whitened = FALSE
) {
  Xw <- as.matrix(Xw)
  n <- nrow(Xw); p <- ncol(Xw)
  if (n < 2 || p < 1) stop("Bad whitened matrix dimensions.")
  if (length(mu) != p) stop("mu length must match ncol(Xw).")

  k_part <- as.integer(r_cap) + 10L
  if (k_part < 0.5 * min(n, p)) {
    # Only the top r_cap eigenvalues and vectors are ever used (m <= r_cap),
    # and the total variance is the squared Frobenius norm, so a partial SVD
    # of the top r_cap + 10 triplets gives the same estimate.
    sv <- irlba::irlba(Xw, nv = k_part, nu = k_part, tol = 1e-10, maxit = 2000L,
                       v = .irlba_start(p))
    lam_feat <- (sv$d^2) / n
    trS <- sum(Xw * Xw) / n
  } else {
    sv <- svd(Xw, nu = 0)
    lam_feat <- (sv$d^2) / n
    trS <- sum(lam_feat)
  }
  gamma <- p / n
  sigma2 <- max(trS / p, eps)
  m <- 0L

  for (it in seq_len(max_iter)) {
    mp_edge <- sigma2 * (1 + sqrt(gamma))^2
    m_new <- sum(lam_feat >= mp_edge)
    m_new <- min(m_new, r_cap, length(lam_feat))
    sum_spikes <- if (m_new > 0) sum(lam_feat[seq_len(m_new)]) else 0
    denom <- p - m_new - (p * m_new) / n
    if (!is.finite(denom) || denom <= eps) denom <- max(p - m_new, 1)
    sigma2_new <- max((trS - sum_spikes) / denom, eps)
    if (m_new == m && abs(sigma2_new - sigma2) / max(sigma2, eps) < tol) {
      m <- m_new; sigma2 <- sigma2_new
      break
    }
    m <- m_new; sigma2 <- sigma2_new
  }

  if (m == 0L) {
    out <- list(
      U_r = matrix(0, p, 0),
      d_r = numeric(0),
      sigma2 = sigma2,
      r = 0L,
      mu = mu,
      ridge = ridge,
      gamma = gamma
    )
    if (return_whitened) out$Xw <- Xw
    return(out)
  }

  # Preserve SigClust-DE's debiased total eigenvalue, then convert to excess variance.
  lambda_total <- pmax(
    lam_feat[seq_len(m)] - sigma2 * (p / n),
    0
  )
  d_r <- pmax(lambda_total - sigma2, 0)
  U_r <- sv$v[, seq_len(m), drop = FALSE]
  out <- list(
    U_r = U_r,
    d_r = d_r,
    sigma2 = sigma2,
    r = m,
    mu = mu,
    ridge = ridge,
    gamma = gamma
  )
  if (return_whitened) out$Xw <- Xw
  out
}


simulate_matrix_normal_spiked_backend <- function(n, p, mu, spatial_backend,
                                                  U_r, d_r, sigma2) {
  if (n != spatial_backend$n) stop("n does not match spatial backend.")
  W0 <- matrix(rnorm(n * p), n, p)
  X0 <- spatial_correlate(spatial_backend, W0) * sqrt(sigma2)

  if (length(d_r) > 0) {
    Wr <- matrix(rnorm(n * length(d_r)), n, length(d_r))
    spatial_spikes <- spatial_correlate(spatial_backend, Wr)
    spatial_spikes <- sweep(
      spatial_spikes,
      MARGIN = 2L,
      STATS = sqrt(d_r),
      FUN = "*"
    )
    Xr <- spatial_spikes %*% t(U_r)
  } else {
    Xr <- matrix(0, n, p)
  }
  M <- matrix(mu, n, p, byrow = TRUE)
  M + X0 + Xr
}

