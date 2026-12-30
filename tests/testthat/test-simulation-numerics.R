test_that("class gains affect the task and background without rescaling artifacts", {
  simulate <- function(cls) {
    sim_eeg_master(4, 400, 8, 4, class_labels = rep(cls, 4),
                   seed = 42, verbose = FALSE)
  }
  x <- simulate(0)
  y <- simulate(1)
  a <- x$audit
  b <- y$audit
  expect_equal(a$Realized_SNR_Neural, rep(5, 4))
  expect_equal(b$Realized_SNR_Neural - a$Realized_SNR_Neural,
               rep(20 * log10(1.5 / 0.8), 4))
  expect_equal(b$Task_Power, 1.5^2 * a$Task_Power)
  expect_equal(b$Background_Power, 0.8^2 * a$Background_Power)
  expect_equal(a$Drift_Power, 0.5 * a$Neural_Power)
  expect_identical(a$Drift_Power, b$Drift_Power)
  expect_identical(a$Fast_Artifact_Power, b$Fast_Artifact_Power)
  fast <- a$Fast_Artifact_Power > 0
  expect_true(any(fast))
  expect_equal(a$Fast_Artifact_Power[fast], a$Neural_Power[fast])
  expect_true(all(is.na(a$Realized_SNR_Artifact[!fast])))

  shape <- function(z) {
    C <- stats::cov(z$data[, , 1])
    C / sum(diag(C))
  }
  expect_gt(norm(shape(x) - shape(y), "F"), 1e-3)
})

test_that("AC power removes per-channel offsets and handles short records", {
  t <- 0:499 / 250
  wave <- cbind(sin(2 * pi * 10 * t), cos(2 * pi * 10 * t))
  expect_equal(calc_ac_power(wave, 250), 0.5, tolerance = 1e-5)
  expect_equal(calc_ac_power(sweep(wave, 2, c(10, -50), "+"), 250),
               calc_ac_power(wave, 250), tolerance = 1e-12)
  expect_equal(calc_ac_power(matrix(7, 1, 3), 250), 0)
  expect_equal(calc_ac_power(matrix(7, 8, 2), 250), 0)
  expect_equal(calc_ac_power(matrix(c(1, 3)), 250), 1)
  # One cosine bin exactly at 0.1 Hz has half amplitude after two passes.
  cutoff <- matrix(cos(pi * (0:9 + 0.5) / 10))
  expect_equal(calc_ac_power(cutoff, 2), 0.125, tolerance = 1e-12)
  expect_error(calc_ac_power(wave, 0.2), "0.2 Hz")
})

test_that("fBm starts at zero and has the requested increment covariance", {
  for (h in c(0.25, 0.5, 0.85)) {
    set.seed(42)
    paths <- replicate(400, .angle_path_fbm(9L, h, 0.05))
    expect_true(all(paths[1, ] == 0))
    increments <- (paths[-1, ] - paths[-9, ]) / 0.05
    expect_lt(abs(mean(increments^2) - 1), 0.1)
    lag1 <- mean(increments[-1, ] * increments[-8, ])
    expect_lt(abs(lag1 - (2^(2 * h - 1) - 1)), 0.1)

    rots <- generate_drift_rotations(2, 6, process = "fbm", hurst = h)
    expect_equal(rots[[1]], diag(2))
    expect_gt(norm(rots[[2]] - diag(2), "F"), 0)
    expect_equal(crossprod(rots[[2]]), diag(2))
  }
  expect_equal(.angle_path_fbm(1L, 0.25, 0.05), 0)
  expect_equal(.angle_path_fbm(4L, 0.85, 0), numeric(4))
})

test_that("one-source VAR coefficients retain the requested pole frequency", {
  for (freq in c(10, 25)) {
    system <- setup_var2_system(1, 128, freq)
    expect_equal(system$Phi1, matrix(1.9 * cos(2 * pi * freq / 128)))
    expect_equal(system$Phi2, matrix(-0.95^2))
  }
})

test_that("the EMG cutoff is validated before any random draw", {
  set.seed(19)
  state <- .Random.seed
  for (fs in c(32, 40)) {
    for (seed in c(1, 3)) {
      expect_error(sim_eeg_master(1, 128, 8, 3, fs, seed = seed, verbose = FALSE), "40 Hz")
    }
    expect_error(sim_artifacts(128, 8, fs, matrix(0, 8, 3)), "40 Hz")
  }
  expect_identical(.Random.seed, state)
})

test_that("single-channel runs preserve trial shape and discard only the gap", {
  session <- sim_multirun_session(2, 2, 1, FALSE, n_time = 64,
                                  n_channels = 1, n_sources = 1, fs = 128, seed = 12)
  full <- sim_eeg_master(5, 64, 1, 1, 128, seed = 12, verbose = FALSE)
  kept <- c(1, 2, 4, 5)
  expect_equal(as.character(session$y), as.character(full$labels[kept]))
  expect_equal(session$x, lapply(kept, function(i) matrix(full$data[, 1, i])))
})
