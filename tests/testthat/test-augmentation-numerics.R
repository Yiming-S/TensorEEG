# Recompute the two diagnostics from the delivered covariance matrices.
median_anchor_distance <- function(x, result) {
  stats::median(mapply(cov_logeuclidean_distance, x[result$anchor], result$cov))
}

identity_residual <- function(covs) {
  logs <- lapply(covs, function(C) {
    eig <- eigen(C, symmetric = TRUE)
    eig$vectors %*% diag(log(eig$values), nrow(C)) %*% t(eig$vectors)
  })
  norm(Reduce("+", logs) / length(logs), "F")
}

test_that("E0 matches the realised G0 median on the bundled anchors", {
  data(example_anchors, package = "TensorEEG", envir = environment())
  for (seed in 1:30) {
    e0 <- augment_cov_amplitude_matched_euclidean(example_anchors, 3, 0.15, seed = seed)
    g0 <- augment_cov_riemannian(example_anchors, 3, 0.15, seed = seed)
    actual <- median_anchor_distance(example_anchors, e0)
    target <- median_anchor_distance(example_anchors, g0)
    expect_equal(e0$diagnostic$rho, actual / target, tolerance = 1e-9)
    expect_true(e0$diagnostic$success && abs(actual / target - 1) <= 0.10)
  }
})

test_that("E0 rescales its noise and reports an infeasible explicit floor", {
  x <- list(diag(c(1, 2)), diag(c(3, 1)))
  e0 <- function(x, ...) augment_cov_amplitude_matched_euclidean(x, seed = 6, ...)
  baseline <- e0(x)
  for (scale in c(1e-13, 1e8)) {
    scaled <- e0(lapply(x, function(C) C * scale))
    expect_equal(scaled$params$sigma_e / scale, baseline$params$sigma_e)
    expect_equal(lapply(scaled$cov, function(C) C / scale), baseline$cov)
  }
  expect_warning(bad <- e0(x, eigenvalue_floor = 100), "E0 missed")
  expect_false(bad$diagnostic$success)
  expect_error(e0(x, tolerance_relative = -0.1), "tolerance_relative")
})

test_that("E0 and A0 handle the 64-channel simulation", {
  sim <- sim_eeg_master(seed = 42, verbose = FALSE)
  x <- tensor_to_cov(sim$data)
  e0 <- augment_cov_amplitude_matched_euclidean(x, 3, 0.15, seed = 1001)
  expect_true(e0$diagnostic$success)
  expect_equal(e0$diagnostic$achieved_distance_e0, median_anchor_distance(x, e0))

  aligned <- augment_cov_alignment_riemannian(x, list(diag(64)))
  d <- aligned$diagnostic
  residual <- identity_residual(aligned$cov)
  expect_true(d$source$converged && d$target$converged)
  expect_equal(d$target$iterations, 0L)
  expect_lt(residual, 1e-6)
  expect_lt(abs(residual - d$source$residual), 1e-8)
})

test_that("A0 preserves small scales and reports the last iterate on failure", {
  data(example_anchors, package = "TensorEEG", envir = environment())
  x <- lapply(example_anchors, function(C) C * 1e-13)
  target <- lapply(x, function(C) C * 4)
  aligned <- augment_cov_alignment_riemannian(x, target)
  expect_equal(unlist(aligned$cov) / 1e-13, unlist(target) / 1e-13,
               tolerance = 1e-8)

  expect_warning(bad <- augment_cov_alignment_riemannian(
    x, list(diag(6)), max_iter = 1L), "source mean did not converge")
  d <- bad$diagnostic$source
  expect_false(d$converged)
  expect_equal(d$iterations, 1L)
  expect_equal(d$residual, identity_residual(bad$cov), tolerance = 1e-8)
  expect_error(augment_cov_alignment_riemannian(x, target, tol = 0), "tol")
  expect_error(augment_cov_alignment_riemannian(x, target, max_iter = 0), "max_iter")
})

test_that("G1 factors once per class and handles one-channel covariances", {
  g1 <- augment_cov_empirical_tangent
  calls <- 0L
  # Count only the calls inside this local copy of the function.
  counter <- function(Sigma) {
    calls <<- calls + 1L
    base::chol(Sigma)
  }
  environment(g1) <- list2env(list(chol = counter), parent = environment(g1))
  x <- lapply(1:6, function(i) matrix(i, 1, 1))
  labels <- rep(c("A", "B"), 3)
  g <- g1(x, labels, n_aug = 2, seed = 2)
  expect_equal(calls, 2L)
  expect_true(all(unlist(g$cov) > 0))
  expect_identical(g$labels, labels[g$anchor])
  expect_identical(g, augment_cov_empirical_tangent(x, labels, n_aug = 2, seed = 2))
})
