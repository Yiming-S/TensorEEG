#' Check Whether a Value is a Whole Number
#'
#' @param x Value to test.
#' @return Logical scalar.
#' @keywords internal
.is_whole_number <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    abs(x - round(x)) < .Machine$double.eps^0.5
}

#' Compute Radial Basis Function (RBF) Kernel
#'
#' @description
#' Calculates the pair-wise Gaussian RBF kernel matrix between two sets of data points.
#' This is used in the spatial module to determine the raw mixing weights based on
#' the Euclidean distance between sensors and sources.
#'
#' @details
#' The kernel is defined as:
#' \deqn{K(x, y) = \exp(-\gamma ||x - y||^2)}
#' where \eqn{\gamma} is determined by the \code{sigma} and \code{standard_scale} parameters.
#'
#' @param x Numeric matrix. First set of coordinates (e.g., Sensor positions).
#'   Rows represent points, columns represent dimensions (x, y, z).
#' @param y Numeric matrix. Second set of coordinates (e.g., Source positions).
#'   Rows represent points, columns represent dimensions.
#' @param sigma Numeric. The bandwidth parameter (standard deviation) of the kernel.
#'   Controls the smoothness/decay of the weights.
#' @param standard_scale Logical. Controls the scaling of the exponent.
#'   If \code{TRUE} (default), \eqn{\gamma = 1 / (2\sigma^2)}.
#'   If \code{FALSE}, \eqn{\gamma = 1 / \sigma^2}.
#'
#' @return A numeric matrix of dimensions \code{nrow(x)} by \code{nrow(y)},
#'   containing the computed kernel weights.
#'
#' @export
rbf_kernel <- function(x, y, sigma, standard_scale = TRUE) {
  x <- as.matrix(x); y <- as.matrix(y)
  stopifnot(ncol(x) == ncol(y), is.numeric(sigma), length(sigma) == 1L, sigma > 0)
  
  xx <- rowSums(x * x)
  yy <- rowSums(y * y)
  
  D2 <- outer(xx, yy, "+") - 2 * tcrossprod(x, y) 
  D2 <- pmax(D2, 0) 
  
  gamma <- if (standard_scale) 1 / (2 * sigma^2) else 1 / (sigma^2)
  exp(-gamma * D2)
}


#' Calculate Effective AC Power (High-Pass Filtered)
#'
#' @description
#' Measures the average power across time and channels after removing
#' channel means and filtering slow drift.
#'
#' @details
#' Each channel is reflected at both ends. On this even extension,
#' the frequency response of a fourth-order 0.1 Hz Butterworth high-pass
#' filter is applied twice (forward and backward). Parseval's identity
#' gives the mean squared amplitude without a minimum padding length.
#' A single time point has zero AC power.
#'
#' @param X Numeric matrix (time x channels). The input EEG data trial.
#' @param fs Numeric. Sampling frequency in Hz, greater than 0.2.
#'
#' @return Mean squared filtered amplitude. Returns 0 for non-finite input.
#'
#' @export
calc_ac_power <- function(X, fs) {
  if(!is.matrix(X) || !is.numeric(X)) {
    stop("X must be a numeric matrix [time x channels].")
  }
  if(nrow(X) < 1 || ncol(X) < 1) {
    stop("X must have at least one row and one column.")
  }
  if (!is.numeric(fs) || length(fs) != 1L || !is.finite(fs) || fs <= 0.2) {
    stop("fs must exceed 0.2 Hz for a 0.1 Hz high-pass cutoff.")
  }
  n <- nrow(X)
  if (n == 1L || any(!is.finite(X))) return(0)

  X <- sweep(X, 2L, colMeans(X), "-")
  # The even extension has zero Nyquist amplitude. Omit DC as well.
  spectrum <- stats::mvfft(rbind(X, X[n:1L, , drop = FALSE]))[2:n, , drop = FALSE]
  omega <- pi * seq_len(n - 1L) / (2 * n)
  gain <- 1 / (1 + (tan(pi * 0.1 / fs) / tan(omega))^8)
  # Positive and negative frequencies have equal power in the 2n-point FFT.
  sum(Mod(spectrum * gain)^2) / (2 * n^2 * ncol(X))
}
