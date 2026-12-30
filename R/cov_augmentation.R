#' Convert an EEG Tensor to a List of Trial Covariance Matrices
#'
#' @description
#' Computes one regularised symmetric positive-definite (SPD) covariance
#' matrix per trial from a 3rd-order EEG tensor. The output list is the
#' canonical input to the manifold-aware augmentation routines in this
#' package and to downstream Riemannian classifiers
#' (e.g.\ \code{pyriemann}'s \code{MDM}).
#'
#' @details
#' Given a tensor
#' \eqn{\mathcal{X} \in \mathbb{R}^{T \times C \times K}}, the trial-wise
#' covariance for trial \eqn{k} is
#' \deqn{\mathbf{C}_k = \frac{1}{T-1} \mathbf{X}_k^{\top} \mathbf{X}_k
#'                       + \lambda \mathbf{I}_C, \quad
#'        \mathbf{X}_k \in \mathbb{R}^{T \times C}, \quad
#'        \mathbf{C}_k \in \mathcal{S}_{++}^{C}.}
#' The ridge term \eqn{\lambda\mathbf{I}_C} guarantees strict positive
#' definiteness for short or low-rank trials. With
#' \code{centre = TRUE}, each trial is mean-centred per channel before
#' the cross-product, matching the convention of \code{stats::cov} and
#' \code{pyriemann.utils.covariance}.
#'
#' @param X_tensor Numeric array with dimensions
#'   \code{[n_time, n_channels, n_trials]} (the format returned by
#'   \code{\link{sim_eeg_master}}).
#' @param ridge Numeric. Diagonal regularisation \eqn{\lambda} added to
#'   each covariance to keep it strictly SPD.
#' @param centre Logical. If \code{TRUE}, mean-centre each trial per
#'   channel before computing the cross-product.
#'
#' @return A list of length \code{n_trials}. Each element is a
#'   \code{n_channels x n_channels} SPD matrix.
#'
#' @seealso \code{\link{augment_cov_riemannian}},
#'   \code{\link{cov_logeuclidean_distance}}.
#' @export
tensor_to_cov <- function(X_tensor, ridge = 1e-6, centre = TRUE) {
  if (!is.array(X_tensor) || length(dim(X_tensor)) != 3L) {
    stop("X_tensor must be a 3D array [time x channel x trial].")
  }
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) ||
      ridge < 0) {
    stop("ridge must be a single non-negative finite number.")
  }
  if (!is.logical(centre) || length(centre) != 1L || is.na(centre)) {
    stop("centre must be TRUE or FALSE.")
  }

  dims <- dim(X_tensor)
  n_time <- dims[1]
  n_channels <- dims[2]
  n_trials <- dims[3]
  if (n_time < 2L) {
    stop("Each trial must have at least 2 time samples to estimate covariance.")
  }

  cov_list <- vector("list", n_trials)
  I_C <- diag(n_channels)
  for (k in seq_len(n_trials)) {
    Xk <- X_tensor[, , k, drop = FALSE]
    dim(Xk) <- c(n_time, n_channels)
    if (centre) {
      Xk <- sweep(Xk, 2, colMeans(Xk), "-")
    }
    C <- crossprod(Xk) / (n_time - 1L)
    C <- 0.5 * (C + t(C))
    cov_list[[k]] <- C + ridge * I_C
  }
  cov_list
}


# Internal: symmetric matrix logarithm via eigendecomposition. Faster and
# more numerically stable on SPD inputs than expm::logm, which uses Schur
# and may complain about complex eigenvalues from rounding.
.spd_logm <- function(C) {
  C <- 0.5 * (C + t(C))
  eig <- eigen(C, symmetric = TRUE)
  vals <- eig$values
  if (any(vals <= 0)) {
    stop("Covariance is not strictly positive definite (min eigenvalue ",
         signif(min(vals), 3), "). Increase 'ridge' in tensor_to_cov().")
  }
  eig$vectors %*% diag(log(vals), nrow = length(vals)) %*% t(eig$vectors)
}


# Internal: symmetric matrix exponential via eigendecomposition. Returns
# an SPD matrix when the input is symmetric.
.spd_expm <- function(Z) {
  Z <- 0.5 * (Z + t(Z))
  eig <- eigen(Z, symmetric = TRUE)
  eig$vectors %*% diag(exp(eig$values), nrow = length(eig$values)) %*% t(eig$vectors)
}


#' Log-Euclidean Distance Between SPD Matrices
#'
#' @description
#' Computes the log-Euclidean distance
#' \deqn{d_{\mathrm{LE}}(\mathbf{C}_1, \mathbf{C}_2)
#'   = \lVert \log(\mathbf{C}_1) - \log(\mathbf{C}_2) \rVert_F,}
#' a metric on the SPD manifold equivalent (up to constants) to the
#' geodesic distance under the affine-invariant metric in a neighbourhood
#' of the identity. It is the standard fidelity score for evaluating
#' covariance-aware augmentation against a real reference.
#'
#' @param C1,C2 Numeric SPD matrices of the same shape.
#'
#' @return A non-negative scalar.
#'
#' @seealso \code{\link{tensor_to_cov}},
#'   \code{\link{augment_cov_riemannian}}.
#' @references
#' Arsigny, V., Fillard, P., Pennec, X., Ayache, N. (2007). Geometric
#' means in a novel vector space structure on symmetric positive-definite
#' matrices. SIAM J. Matrix Anal. Appl., 29(1), 328--347.
#' @export
cov_logeuclidean_distance <- function(C1, C2) {
  if (!is.matrix(C1) || !is.matrix(C2) || !all(dim(C1) == dim(C2))) {
    stop("C1 and C2 must be matrices of the same shape.")
  }
  Z1 <- .spd_logm(C1)
  Z2 <- .spd_logm(C2)
  sqrt(sum((Z1 - Z2)^2))
}


#' Riemannian (Log-Euclidean) Augmentation of Trial Covariance Matrices
#'
#' @description
#' Implements the G0 method in Shen (2026), \doi{10.3390/sym18121952}. For
#' each anchor covariance matrix \eqn{\mathbf{C}_i} the function maps to
#' the log-Euclidean tangent space, adds class-preserving symmetric
#' Gaussian perturbation and an optional session-drift component, and
#' maps back to \eqn{\mathcal{S}_{++}^{C}}. Output matrices are SPD by
#' construction.
#'
#' @details
#' For each anchor \eqn{\mathbf{C}_i \in \mathcal{S}_{++}^{C}} and for
#' each of \code{n_aug} replicates the procedure is:
#' \enumerate{
#'   \item \eqn{\mathbf{Z}_i \gets \log(\mathbf{C}_i)} (symmetric matrix
#'         logarithm).
#'   \item Sample a symmetric perturbation
#'         \eqn{\mathbf{E}_i = (\mathbf{G}_i + \mathbf{G}_i^{\top})/2}
#'         with \eqn{\mathbf{G}_i \sim \mathcal{N}(0, \sigma^2 \mathbf{I})}.
#'   \item Optionally add a session-drift term
#'         \eqn{\mathbf{D}_{\Delta}(\theta)} (also symmetric) when
#'         \code{drift} is provided.
#'   \item \eqn{\tilde{\mathbf{Z}}_i \gets \mathbf{Z}_i + \mathbf{E}_i
#'                                + \mathbf{D}_{\Delta}(\theta).}
#'   \item \eqn{\tilde{\mathbf{C}}_i \gets \exp(\tilde{\mathbf{Z}}_i).}
#' }
#' The returned object is a flat list of \code{length(cov_list) * n_aug}
#' SPD matrices in anchor-major order; companion vectors carry the source
#' anchor index, the augmentation replicate index, and the propagated
#' class label.
#'
#' @param cov_list List of SPD matrices (e.g.\ output of
#'   \code{\link{tensor_to_cov}}). All matrices must share the same
#'   dimension.
#' @param n_aug Integer. Number of synthetic covariance replicates per
#'   anchor (default 5).
#' @param sigma Numeric. Standard deviation of the symmetric Gaussian
#'   tangent-space perturbation (default 0.10).
#' @param drift Optional numeric matrix of the same dimension as the
#'   covariance matrices. If supplied, added to every replicate (after
#'   symmetrisation) to simulate cross-session drift in tangent space.
#' @param labels Optional vector of length \code{length(cov_list)}. Each
#'   replicate inherits its anchor's label.
#' @param seed Optional integer. Sets the RNG seed for reproducibility.
#'
#' @return A list with elements
#' \describe{
#'   \item{\code{cov}}{List of length \code{length(cov_list) * n_aug} of
#'     SPD covariance matrices.}
#'   \item{\code{anchor}}{Integer vector of anchor indices.}
#'   \item{\code{replicate}}{Integer vector of within-anchor replicate
#'     indices.}
#'   \item{\code{labels}}{Vector of inherited labels (or \code{NULL} if
#'     \code{labels} was not supplied).}
#'   \item{\code{params}}{List of \code{sigma}, \code{n_aug}, and
#'     \code{seed} used.}
#' }
#'
#' @seealso \code{\link{tensor_to_cov}},
#'   \code{\link{cov_logeuclidean_distance}}.
#' @references
#' Pennec, X., Fillard, P., Ayache, N. (2006). A Riemannian framework
#' for tensor computing. Int. J. Comput. Vis., 66(1), 41--66.
#' Arsigny, V., Fillard, P., Pennec, X., Ayache, N. (2007). Geometric
#' means in a novel vector space structure on symmetric positive-definite
#' matrices. SIAM J. Matrix Anal. Appl., 29(1), 328--347.
#' @examples
#' set.seed(1)
#' sim <- sim_eeg_master(n_trials = 8, n_time = 200, n_channels = 6,
#'                       n_sources = 4, seed = 1, verbose = FALSE)
#' cov_list <- tensor_to_cov(sim$data)
#' aug <- augment_cov_riemannian(cov_list, n_aug = 3, sigma = 0.05,
#'                               labels = sim$labels, seed = 42)
#' length(aug$cov)
#' table(aug$anchor)
#' @importFrom stats rnorm
#' @export
augment_cov_riemannian <- function(cov_list, n_aug = 5L, sigma = 0.10,
                                   drift = NULL, labels = NULL,
                                   seed = NULL) {
  if (!is.list(cov_list) || length(cov_list) < 1L) {
    stop("cov_list must be a non-empty list of SPD matrices.")
  }
  if (!.is_whole_number(n_aug) || n_aug < 1L) {
    stop("n_aug must be a positive integer.")
  }
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) ||
      sigma < 0) {
    stop("sigma must be a single non-negative finite number.")
  }
  n_aug <- as.integer(round(n_aug))
  .warn_synthetic_real_ratio(n_aug, length(cov_list))

  p <- nrow(cov_list[[1L]])
  if (is.null(p) || p < 1L) {
    stop("First element of cov_list is not a square matrix.")
  }
  for (k in seq_along(cov_list)) {
    Ck <- cov_list[[k]]
    if (!is.matrix(Ck) || nrow(Ck) != p || ncol(Ck) != p) {
      stop(sprintf("cov_list[[%d]] must be a %d x %d matrix.", k, p, p))
    }
  }

  drift_sym <- NULL
  if (!is.null(drift)) {
    if (!is.matrix(drift) || nrow(drift) != p || ncol(drift) != p) {
      stop(sprintf("drift must be a %d x %d matrix.", p, p))
    }
    drift_sym <- 0.5 * (drift + t(drift))
  }

  if (!is.null(labels)) {
    if (length(labels) != length(cov_list)) {
      stop("labels must have length equal to length(cov_list).")
    }
  }

  if (!is.null(seed)) {
    if (!.is_whole_number(seed)) {
      stop("seed must be a single finite integer.")
    }
    set.seed(as.integer(round(seed)))
  }

  total <- length(cov_list) * n_aug
  out_cov <- vector("list", total)
  anchor_idx <- integer(total)
  rep_idx <- integer(total)
  out_labels <- if (is.null(labels)) NULL else rep(labels[1], total)

  pos <- 1L
  for (i in seq_along(cov_list)) {
    Z_i <- .spd_logm(cov_list[[i]])
    for (r in seq_len(n_aug)) {
      G <- matrix(stats::rnorm(p * p, sd = sigma), p, p)
      E <- 0.5 * (G + t(G))
      Z_aug <- Z_i + E
      if (!is.null(drift_sym)) {
        Z_aug <- Z_aug + drift_sym
      }
      out_cov[[pos]] <- .spd_expm(Z_aug)
      anchor_idx[pos] <- i
      rep_idx[pos] <- r
      if (!is.null(out_labels)) {
        out_labels[pos] <- labels[i]
      }
      pos <- pos + 1L
    }
  }

  list(
    cov = out_cov,
    anchor = anchor_idx,
    replicate = rep_idx,
    labels = out_labels,
    params = list(sigma = sigma, n_aug = n_aug, seed = seed)
  )
}


# Internal: project a symmetric matrix onto the SPD cone by clipping
# eigenvalues at a small floor.
.spd_project <- function(M, floor = 1e-6) {
  S <- 0.5 * (M + t(M))
  eig <- eigen(S, symmetric = TRUE)
  # Keep the clipped spectrum resolvable at the magnitude of the input.
  roundoff <- .Machine$double.eps * nrow(S) * max(abs(eig$values))
  vals <- pmax(eig$values, floor, roundoff)
  projected <- eig$vectors %*% diag(vals, nrow = length(vals)) %*% t(eig$vectors)
  0.5 * (projected + t(projected))
}


# Internal: anchor-to-augmented log-Euclidean distance vector for a paired
# (anchors, augmented, anchor_idx) tuple.
.anchor_log_distances <- function(anchors_log, augmented_cov, anchor_idx) {
  d <- numeric(length(augmented_cov))
  for (k in seq_along(augmented_cov)) {
    Z_aug <- .spd_logm(augmented_cov[[k]])
    diff <- Z_aug - anchors_log[[anchor_idx[k]]]
    d[k] <- sqrt(sum(diff^2))
  }
  d
}


# The warning uses the total number of anchors. Shen (2026) reports
# calibration budgets per class and compares two LDA covariance estimators.
.warn_synthetic_real_ratio <- function(n_aug, n_anchor,
                                       ratio_threshold = 3L,
                                       lower_anchor = 10L,
                                       upper_anchor = 40L) {
  if (n_aug >= ratio_threshold &&
      n_anchor >= lower_anchor &&
      n_anchor < upper_anchor) {
    warning(sprintf(
      paste0("Synthetic-to-real ratio %d:1 with %d real anchors. ",
             "Check G0 against a real-only baseline. On BNCI2014_001 at ",
             "30 trials per class and a 3:1 ratio, the effect depended on ",
             "the LDA covariance estimator (Shen, 2026, doi:10.3390/sym18121952)."),
      as.integer(n_aug), as.integer(n_anchor)),
      call. = FALSE)
  }
  invisible(NULL)
}


#' Amplitude-Matched Euclidean Covariance Perturbation (E0)
#'
#' @description
#' Off-manifold negative-control augmentation that perturbs covariance
#' matrices in the ambient Euclidean space and projects back to the SPD
#' cone. The Gaussian noise scale \eqn{\sigma_E} is calibrated so that
#' the median anchor-to-augmented log-Euclidean distance matches that
#' of \code{\link{augment_cov_riemannian}} (G0) at a reference \code{sigma}.
#' Synthetic covariances inherit their anchor labels.
#'
#' @details
#' E0 draws symmetric Gaussian noise once per replicate. It scales the same
#' draws throughout the search, projects each perturbed matrix onto the SPD
#' cone, and measures the median log-Euclidean distance to the anchors.
#' Starting from the median minimum anchor eigenvalue times \code{g0_sigma},
#' the search doubles the noise scale to bracket the target and then bisects
#' the interval. It returns the closest evaluated stack and warns if the
#' achieved distance exceeds the requested relative tolerance.
#'
#' @param cov_list List of SPD anchor covariance matrices.
#' @param n_aug Integer. Number of synthetic replicates per anchor.
#' @param g0_sigma Numeric. Tangent perturbation scale that defines the
#'   matching target for E0 (default 0.10, paired with the default of
#'   \code{\link{augment_cov_riemannian}}).
#' @param labels Optional vector of anchor labels (inherited verbatim).
#' @param seed Optional integer RNG seed for reproducibility.
#' @param eigenvalue_floor Positive absolute eigenvalue floor for projection.
#'   By default, use one millionth of the median per-anchor mean variance,
#'   capped at half the smallest anchor eigenvalue. Projection also protects
#'   against floating-point roundoff at the scale of each matrix.
#' @param tolerance_relative Relative tolerance for the amplitude match
#'   (target \eqn{|\rho - 1| \le} this; default 0.10).
#'
#' @return A list with the same shape as
#'   \code{\link{augment_cov_riemannian}} plus a \code{diagnostic}
#'   element giving the achieved amplitude-match \eqn{\rho =
#'   \mathrm{median}(d_{E0}) / \mathrm{median}(d_{G0})}.
#' @seealso \code{\link{augment_cov_riemannian}}.
#' @importFrom stats rnorm median
#' @export
augment_cov_amplitude_matched_euclidean <- function(cov_list, n_aug = 5L,
                                                     g0_sigma = 0.10,
                                                     labels = NULL,
                                                     seed = NULL,
                                                     eigenvalue_floor = NULL,
                                                     tolerance_relative = 0.10) {
  if (!is.list(cov_list) || length(cov_list) < 1L) {
    stop("cov_list must be a non-empty list of SPD matrices.")
  }
  if (!.is_whole_number(n_aug) || n_aug < 1L) {
    stop("n_aug must be a positive integer.")
  }
  if (!is.numeric(g0_sigma) || length(g0_sigma) != 1L ||
      !is.finite(g0_sigma) || g0_sigma <= 0) {
    stop("g0_sigma must be a single positive finite number.")
  }
  if (!is.null(eigenvalue_floor) &&
      (!is.numeric(eigenvalue_floor) || length(eigenvalue_floor) != 1L ||
       !is.finite(eigenvalue_floor) || eigenvalue_floor <= 0)) {
    stop("eigenvalue_floor must be a positive finite number.")
  }
  if (!is.numeric(tolerance_relative) || length(tolerance_relative) != 1L ||
      !is.finite(tolerance_relative) || tolerance_relative < 0) {
    stop("tolerance_relative must be a non-negative finite number.")
  }
  if (!is.null(labels) && length(labels) != length(cov_list)) {
    stop("labels must have length equal to length(cov_list).")
  }
  n_aug <- as.integer(round(n_aug))

  p <- nrow(cov_list[[1L]])
  if (is.null(p) || p < 1L) {
    stop("cov_list must contain non-empty SPD matrices.")
  }
  for (k in seq_along(cov_list)) {
    Ck <- cov_list[[k]]
    if (!is.matrix(Ck) || nrow(Ck) != p || ncol(Ck) != p) {
      stop(sprintf("cov_list[[%d]] must be a %d x %d matrix.", k, p, p))
    }
  }

  if (!is.null(seed)) {
    if (!.is_whole_number(seed)) stop("seed must be a single integer.")
    set.seed(as.integer(round(seed)))
  }

  anchors_log <- lapply(cov_list, .spd_logm)

  minima <- vapply(cov_list, function(C) {
    min(eigen(0.5 * (C + t(C)), symmetric = TRUE, only.values = TRUE)$values)
  }, numeric(1))
  if (is.null(eigenvalue_floor)) {
    scales <- vapply(cov_list, function(C) mean(diag(C)), numeric(1))
    eigenvalue_floor <- min(1e-6 * stats::median(scales), 0.5 * min(minima))
  }

  # Use G0's random draws for the target. E0 uses a second, fixed set.
  idx <- rep(seq_along(cov_list), each = n_aug)
  gaussian <- function(sd) {
    G <- matrix(stats::rnorm(p * p, sd = sd), p, p)
    0.5 * (G + t(G))
  }
  target_distance <- stats::median(vapply(idx, function(i) {
    norm(gaussian(g0_sigma), "F")
  }, numeric(1)))
  if (!is.finite(target_distance) || target_distance <= 0) {
    stop("g0_sigma produced an invalid target distance.")
  }
  noise <- lapply(idx, function(i) gaussian(1))

  # Keep the actual best stack. Resampling at the selected scale would
  # invalidate the calibration, especially with few anchors.
  lower <- 0
  upper <- Inf
  scale <- g0_sigma * stats::median(minima)
  best_error <- Inf
  for (step in seq_len(60L)) {
    samples <- lapply(seq_along(idx), function(k) {
      .spd_project(cov_list[[idx[k]]] + scale * noise[[k]], eigenvalue_floor)
    })
    achieved <- stats::median(.anchor_log_distances(anchors_log, samples, idx))
    error <- abs(achieved / target_distance - 1)
    if (step == 1L || error < best_error) {
      best_error <- error
      sigma_e <- scale
      result <- list(cov = samples, idx = idx, med = achieved)
    }
    if (best_error <= min(1e-3, tolerance_relative)) break
    if (achieved < target_distance) lower <- scale else upper <- scale
    scale <- if (is.finite(upper)) lower + (upper - lower) / 2 else 2 * lower
    if (!is.finite(scale) || scale == lower || scale == upper) break
  }
  rho <- result$med / target_distance
  if (best_error > tolerance_relative) {
    warning(sprintf("E0 missed the requested amplitude tolerance (rho = %.6g).", rho),
            call. = FALSE)
  }
  out_labels <- if (is.null(labels)) NULL else labels[result$idx]
  list(
    cov = result$cov,
    anchor = result$idx,
    replicate = rep(seq_len(n_aug), times = length(cov_list)),
    labels = out_labels,
    params = list(g0_sigma = g0_sigma, sigma_e = sigma_e, n_aug = n_aug,
                  seed = seed, eigenvalue_floor = eigenvalue_floor),
    diagnostic = list(target_distance_g0 = target_distance,
                      achieved_distance_e0 = result$med,
                      rho = rho,
                      tolerance = tolerance_relative,
                      success = abs(rho - 1) <= tolerance_relative)
  )
}


#' Empirical Tangent Gaussian Augmentation (G1)
#'
#' @description
#' Geometry-preserving augmentation that adds class-aware Gaussian
#' perturbation in the log-Euclidean tangent space. For each class
#' \eqn{c}, the empirical tangent covariance \eqn{\hat\Sigma_c} is
#' estimated from the half-vectorised log-covariances of the same-class
#' anchors using fixed diagonal shrinkage. The covariance is factored
#' once per class. Samples are drawn from
#' \eqn{\mathcal{N}(\mathbf{0}, \hat\Sigma_c)} and added at scale
#' \code{sigma}.
#'
#' @param cov_list List of SPD anchor covariance matrices.
#' @param labels Vector of anchor labels (required for class-aware
#'   dispersion estimation).
#' @param n_aug Integer. Number of synthetic replicates per anchor.
#' @param sigma Numeric tangent perturbation scale (default 0.10).
#' @param shrinkage Numeric in [0, 1]. Linear shrinkage intensity toward
#'   the diagonal (default 0.10). Set to 0 to use the raw sample
#'   covariance when class size permits.
#' @param seed Optional integer RNG seed.
#'
#' @return A list with elements \code{cov}, \code{anchor}, \code{replicate},
#'   \code{labels}, \code{params}.
#' @importFrom stats rnorm cov
#' @export
augment_cov_empirical_tangent <- function(cov_list, labels, n_aug = 5L,
                                          sigma = 0.10, shrinkage = 0.10,
                                          seed = NULL) {
  if (!is.list(cov_list) || length(cov_list) < 2L) {
    stop("cov_list must contain at least two anchors.")
  }
  if (length(labels) != length(cov_list)) {
    stop("labels must have length equal to length(cov_list).")
  }
  if (!.is_whole_number(n_aug) || n_aug < 1L) stop("n_aug must be positive integer.")
  if (sigma < 0) stop("sigma must be non-negative.")
  if (shrinkage < 0 || shrinkage > 1) stop("shrinkage must lie in [0, 1].")
  n_aug <- as.integer(round(n_aug))

  p <- nrow(cov_list[[1L]])
  d_dim <- p * (p + 1L) / 2L
  triu <- which(upper.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
  weight <- ifelse(triu[, 1] == triu[, 2], 1, sqrt(2))

  if (!is.null(seed)) {
    if (!.is_whole_number(seed)) stop("seed must be a single integer.")
    set.seed(as.integer(round(seed)))
  }

  anchors_log <- lapply(cov_list, .spd_logm)
  vech_log <- function(Z) Z[triu] * weight
  unvech <- function(z) {
    M <- matrix(0, p, p)
    M[triu] <- z / weight
    M[lower.tri(M)] <- t(M)[lower.tri(M)]
    0.5 * (M + t(M))
  }

  z_anchors <- do.call(rbind, lapply(anchors_log, vech_log))
  if (anyNA(labels)) stop("labels must not contain missing values.")
  class_id <- match(labels, unique(labels))
  factors <- lapply(seq_len(max(class_id)), function(id) {
    z_cls <- z_anchors[class_id == id, , drop = FALSE]
    if (nrow(z_cls) < 2L) return(diag(d_dim))
    sample_cov <- stats::cov(z_cls)
    target <- diag(diag(sample_cov), nrow = d_dim)
    Sigma <- (1 - shrinkage) * sample_cov + shrinkage * target +
      1e-10 * diag(d_dim)
    tryCatch(chol(Sigma), error = function(e) {
      ev <- eigen(Sigma, symmetric = TRUE)
      sqrt(pmax(ev$values, 0)) * t(ev$vectors)
    })
  })

  total <- length(cov_list) * n_aug
  out_cov <- vector("list", total)
  anchor_idx <- integer(total)
  rep_idx <- integer(total)
  out_labels <- labels[1]
  out_labels <- rep(out_labels, total)

  pos <- 1L
  for (i in seq_along(cov_list)) {
    cls <- labels[i]
    factor_c <- factors[[class_id[i]]]
    z_i <- z_anchors[i, ]
    for (r in seq_len(n_aug)) {
      eps <- as.numeric(stats::rnorm(d_dim) %*% factor_c)
      z_aug <- z_i + sigma * eps
      Z_aug <- unvech(z_aug)
      out_cov[[pos]] <- .spd_expm(Z_aug)
      anchor_idx[pos] <- i
      rep_idx[pos] <- r
      out_labels[pos] <- cls
      pos <- pos + 1L
    }
  }

  list(cov = out_cov, anchor = anchor_idx, replicate = rep_idx,
       labels = out_labels,
       params = list(sigma = sigma, shrinkage = shrinkage,
                     n_aug = n_aug, seed = seed))
}


#' Log-Euclidean Geodesic Mixup Augmentation (G2)
#'
#' @description
#' Class-aware log-Euclidean geodesic interpolation between same-class
#' anchor covariances. For each anchor and replicate, a same-class
#' partner \eqn{\mathbf{C}_j} and a Beta-distributed weight
#' \eqn{\alpha \sim \mathrm{Beta}(a, a)} are sampled, and the synthetic
#' covariance is
#' \deqn{\tilde{\mathbf{C}} = \exp\!\big( (1-\alpha) \log \mathbf{C}_i
#'   + \alpha \log \mathbf{C}_j \big).}
#' Shen (2026), \doi{10.3390/sym18121952}, evaluated G2 on four
#' motor imagery datasets and measured both within-class variation
#' and cross-session decoding accuracy.
#'
#' @param cov_list List of SPD anchor covariance matrices.
#' @param labels Vector of anchor labels.
#' @param n_aug Integer. Number of synthetic replicates per anchor.
#' @param beta_alpha Positive numeric. Symmetric Beta concentration
#'   (default 1.0 = uniform on \eqn{[0, 1]}).
#' @param seed Optional integer RNG seed.
#'
#' @return A list with \code{cov}, \code{anchor}, \code{replicate},
#'   \code{labels}, \code{params}, plus a \code{trace} sublist recording
#'   the partner index and \eqn{\alpha} for each synthetic trial.
#' @importFrom stats rbeta
#' @export
augment_cov_geodesic_mixup <- function(cov_list, labels, n_aug = 5L,
                                       beta_alpha = 1.0, seed = NULL) {
  if (!is.list(cov_list) || length(cov_list) < 2L) {
    stop("cov_list must contain at least two anchors.")
  }
  if (length(labels) != length(cov_list)) {
    stop("labels must have length equal to length(cov_list).")
  }
  if (!.is_whole_number(n_aug) || n_aug < 1L) stop("n_aug must be positive integer.")
  if (beta_alpha <= 0) stop("beta_alpha must be positive.")
  n_aug <- as.integer(round(n_aug))

  p <- nrow(cov_list[[1L]])
  if (!is.null(seed)) {
    if (!.is_whole_number(seed)) stop("seed must be a single integer.")
    set.seed(as.integer(round(seed)))
  }
  anchors_log <- lapply(cov_list, .spd_logm)

  classes <- sort(unique(labels))
  same_class <- list()
  for (cls in classes) same_class[[as.character(cls)]] <- which(labels == cls)

  total <- length(cov_list) * n_aug
  out_cov <- vector("list", total)
  anchor_idx <- integer(total)
  rep_idx <- integer(total)
  partner_idx <- integer(total)
  alpha_vals <- numeric(total)
  out_labels <- labels[1]
  out_labels <- rep(out_labels, total)

  pos <- 1L
  for (i in seq_along(cov_list)) {
    cls <- labels[i]
    candidates <- setdiff(same_class[[as.character(cls)]], i)
    if (length(candidates) == 0L) candidates <- same_class[[as.character(cls)]]
    Z_i <- anchors_log[[i]]
    for (r in seq_len(n_aug)) {
      partner <- if (length(candidates) == 1L) candidates else
        sample(candidates, size = 1L)
      alpha <- stats::rbeta(1, beta_alpha, beta_alpha)
      Z_j <- anchors_log[[partner]]
      Z_aug <- (1 - alpha) * Z_i + alpha * Z_j
      out_cov[[pos]] <- .spd_expm(Z_aug)
      anchor_idx[pos] <- i
      rep_idx[pos] <- r
      partner_idx[pos] <- partner
      alpha_vals[pos] <- alpha
      out_labels[pos] <- cls
      pos <- pos + 1L
    }
  }

  list(cov = out_cov, anchor = anchor_idx, replicate = rep_idx,
       labels = out_labels,
       trace = list(partner = partner_idx, alpha = alpha_vals),
       params = list(beta_alpha = beta_alpha, n_aug = n_aug, seed = seed))
}


# Internal: affine-invariant Riemannian (geometric) mean of an SPD stack.
# Keep the roots and residual from the same iterate used for alignment.
.riemann_mean <- function(cov_list, max_iter, tol, side) {
  evaluate <- function(M) {
    eig <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
    if (any(eig$values <= 0)) stop("The covariance mean must be positive definite.")
    root <- sqrt(eig$values)
    sqrt_M <- eig$vectors %*% (root * t(eig$vectors))
    inv_sqrt <- eig$vectors %*% ((1 / root) * t(eig$vectors))
    tangent <- matrix(0, nrow(M), ncol(M))
    for (C in cov_list) {
      tangent <- tangent + .spd_logm(inv_sqrt %*% C %*% inv_sqrt)
    }
    tangent <- tangent / length(cov_list)
    list(root = sqrt_M, inverse = inv_sqrt, tangent = tangent,
         residual = norm(tangent, "F"))
  }

  current <- evaluate(Reduce("+", cov_list) / length(cov_list))
  iterations <- 0L
  step <- 1
  while (iterations < max_iter && current$residual > tol) {
    # Shorten a step if the trial mean loses positive definiteness or
    # the residual does not decrease sufficiently. Reuse accepted steps.
    candidate <- tryCatch({
      update <- current$root %*% .spd_expm(step * current$tangent) %*% current$root
      evaluate(update)
    }, error = function(e) NULL)
    if (is.null(candidate) || !is.finite(candidate$residual) ||
        candidate$residual > max(tol, current$residual * (1 - 0.2 * step))) {
      step <- step / 2
      if (step < 2^-20) break
      next
    }
    current <- candidate
    iterations <- iterations + 1L
  }

  converged <- current$residual <= tol
  if (!converged) {
    warning(sprintf("A0 %s mean did not converge after %d updates (residual %.6g, tol %.6g).",
                    side, iterations, current$residual, tol), call. = FALSE)
  }
  list(root = current$root, inverse = current$inverse,
       diagnostic = list(iterations = iterations, residual = current$residual,
                         converged = converged))
}


#' Riemannian Alignment of Source Covariances Toward a Target Manifold (A0)
#'
#' @description
#' Transductive alignment baseline. Whitens the source-session anchor
#' covariances toward the affine-invariant Riemannian mean of an
#' \emph{unlabeled} target-session covariance stack via
#' \deqn{\mathbf{W} = \mathbf{M}_T^{1/2} \mathbf{M}_S^{-1/2},
#'   \quad \tilde{\mathbf{C}}_i = \mathbf{W} \mathbf{C}_i \mathbf{W}^{\top}.}
#' A0 uses unlabeled target covariances. Shen (2026),
#' \doi{10.3390/sym18121952}, reported this transductive comparator
#' separately in the supplement and excluded it from both families
#' of non-inferiority tests.
#'
#' @param source_cov_list List of SPD source-session covariances (anchors).
#' @param target_cov_list List of SPD target-session covariances
#'   (\strong{unlabeled} target data; only their geometry is used).
#' @param labels Optional vector of anchor labels (passed through).
#'
#' @param max_iter Maximum number of accepted updates per mean.
#' @param tol Convergence threshold for the Frobenius norm of the mean
#'   log matrix after whitening by the current mean.
#'
#' @return A list with elements \code{cov} (aligned anchors), \code{labels},
#'   \code{params}, and \code{diagnostic}. The \code{source} and
#'   \code{target} entries in \code{diagnostic} each give the number of
#'   accepted updates (\code{iterations}), the final \code{residual} and
#'   the logical flag \code{converged}. If a mean misses the tolerance,
#'   the function warns and uses the last accepted estimate.
#' @export
augment_cov_alignment_riemannian <- function(source_cov_list,
                                             target_cov_list,
                                             labels = NULL,
                                             max_iter = 100L,
                                             tol = 1e-6) {
  if (!is.list(source_cov_list) || length(source_cov_list) < 1L) {
    stop("source_cov_list must be a non-empty list of SPD matrices.")
  }
  if (!is.list(target_cov_list) || length(target_cov_list) < 1L) {
    stop("target_cov_list must be a non-empty list of SPD matrices.")
  }
  p <- nrow(source_cov_list[[1L]])
  for (C in c(source_cov_list, target_cov_list)) {
    if (is.null(p) || p < 1L || !is.matrix(C) || !is.numeric(C) ||
        nrow(C) != p || ncol(C) != p || any(!is.finite(C))) {
      stop("source and target covariances must be finite square matrices of the same dimension.")
    }
  }
  if (!is.null(labels) && length(labels) != length(source_cov_list)) {
    stop("labels must have length equal to length(source_cov_list).")
  }
  if (!.is_whole_number(max_iter) || max_iter < 1L) {
    stop("max_iter must be a positive integer.")
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("tol must be a positive finite number.")
  }

  source <- .riemann_mean(source_cov_list, max_iter, tol, "source")
  target <- .riemann_mean(target_cov_list, max_iter, tol, "target")
  W <- target$root %*% source$inverse

  aligned <- lapply(source_cov_list, function(Ci) {
    A <- W %*% Ci %*% t(W)
    0.5 * (A + t(A))
  })

  list(cov = aligned, labels = labels,
       params = list(uses_target = "unlabeled_covariance_only",
                     max_iter = max_iter, tol = tol),
       diagnostic = list(source = source$diagnostic, target = target$diagnostic))
}
