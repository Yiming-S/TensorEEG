helper_spd <- function(p, seed) {
  set.seed(seed)
  A <- matrix(stats::rnorm(p * p), p, p)
  A %*% t(A) + p * diag(p)
}

helper_write_manifest <- function(path, method, method_seed,
                                   real_ids_class0,
                                   real_ids_class1) {
  json_list <- function(v) {
    paste0("[", paste(as.integer(v), collapse = ", "), "]")
  }
  rows <- data.frame(
    dataset = c("DummySet", "DummySet"),
    subject = c(1L, 1L),
    budget_per_class = c(length(real_ids_class0),
                          length(real_ids_class0)),
    resample_id = c(0L, 0L),
    method_code = c(method, method),
    class_label = c(0L, 1L),
    n_real_trials = c(length(real_ids_class0),
                       length(real_ids_class1)),
    real_trial_ids = c(json_list(real_ids_class0),
                        json_list(real_ids_class1)),
    real_seed = c(123L, 123L),
    method_seed = c(method_seed, method_seed),
    n_synthetic_per_anchor = c(if (method == "R0") 0L else 3L,
                                if (method == "R0") 0L else 3L),
    target_session_ids_used = c("false", "false"),
    status = c("ok", "ok"),
    notes = c("", ""),
    stringsAsFactors = FALSE
  )
  write.csv(rows, path, row.names = FALSE)
}

# ---------------------------------------------------------------------
# read_calibration_manifest
# ---------------------------------------------------------------------

test_that("read_calibration_manifest parses real_trial_ids JSON", {
  tmp <- tempfile(fileext = ".csv")
  helper_write_manifest(tmp, "G0", method_seed = 42L,
                         real_ids_class0 = c(0L, 3L, 5L),
                         real_ids_class1 = c(1L, 4L, 7L))
  df <- read_calibration_manifest(tmp)
  expect_equal(nrow(df), 2L)
  expect_type(df$real_trial_ids, "list")
  expect_equal(df$real_trial_ids[[1L]], c(0L, 3L, 5L))
  expect_equal(df$real_trial_ids[[2L]], c(1L, 4L, 7L))
  unlink(tmp)
})

test_that("read_calibration_manifest fails on missing columns", {
  tmp <- tempfile(fileext = ".csv")
  write.csv(data.frame(dataset = "x"), tmp, row.names = FALSE)
  expect_error(read_calibration_manifest(tmp), "missing required")
  unlink(tmp)
})

# ---------------------------------------------------------------------
# replay_from_manifest dispatches the correct method
# ---------------------------------------------------------------------

test_that("replay_from_manifest reproduces G0 from manifest seed", {
  tmp <- tempfile(fileext = ".csv")
  helper_write_manifest(tmp, "G0", method_seed = 42L,
                         real_ids_class0 = c(0L, 1L, 2L),
                         real_ids_class1 = c(3L, 4L, 5L))
  manifest <- read_calibration_manifest(tmp)

  source_cov <- lapply(1:6, function(k) helper_spd(4L, 100L + k))
  source_labels <- c(0L, 0L, 0L, 1L, 1L, 1L)
  res <- replay_from_manifest(manifest, source_cov, source_labels,
                               ratio_per_anchor = 3L, g0_sigma = 0.10)
  expect_length(res$cov, 18L)
  expect_equal(res$labels, source_labels[res$anchor])
  unlink(tmp)
})

test_that("replay_from_manifest returns empty stack for R0 method", {
  tmp <- tempfile(fileext = ".csv")
  helper_write_manifest(tmp, "R0", method_seed = 42L,
                         real_ids_class0 = c(0L, 1L),
                         real_ids_class1 = c(2L, 3L))
  manifest <- read_calibration_manifest(tmp)

  source_cov <- lapply(1:4, function(k) helper_spd(3L, 200L + k))
  source_labels <- c(0L, 0L, 1L, 1L)
  res <- replay_from_manifest(manifest, source_cov, source_labels)
  expect_length(res$cov, 0L)
  expect_equal(length(res$anchors_used), 4L)
  unlink(tmp)
})

test_that("replay_from_manifest rejects A0 (transductive)", {
  tmp <- tempfile(fileext = ".csv")
  helper_write_manifest(tmp, "A0", method_seed = 42L,
                         real_ids_class0 = c(0L, 1L),
                         real_ids_class1 = c(2L, 3L))
  manifest <- read_calibration_manifest(tmp)

  source_cov <- lapply(1:4, function(k) helper_spd(3L, 300L + k))
  expect_error(
    replay_from_manifest(manifest, source_cov, c(0L, 0L, 1L, 1L)),
    "A0.*transductive"
  )
  unlink(tmp)
})

# ---------------------------------------------------------------------
# generate_drift_rotations: fBm option
# ---------------------------------------------------------------------

test_that("generate_drift_rotations produces orthogonal matrices under fbm", {
  set.seed(7L)
  R_list <- generate_drift_rotations(n_sources = 5L, n_trials = 10L,
                                      sigma_eps = 0.05,
                                      process = "fbm", hurst = 0.85)
  expect_length(R_list, 10L)
  for (R in R_list) {
    expect_equal(R %*% t(R), diag(nrow(R)), tolerance = 1e-8)
  }
})

test_that("generate_drift_rotations rejects invalid hurst", {
  expect_error(generate_drift_rotations(3L, 5L, process = "fbm",
                                         hurst = 0),
               "in \\(0, 1\\)")
  expect_error(generate_drift_rotations(3L, 5L, process = "fbm",
                                         hurst = 1.5),
               "in \\(0, 1\\)")
})

test_that("the manifest ratio drives replay unless explicitly overridden", {
  csv <- tempfile(fileext = ".csv")
  helper_write_manifest(csv, "G2", 42L, 0:1, 2:3)
  group <- read_calibration_manifest(csv)
  unlink(csv)
  group$n_synthetic_per_anchor <- 1L
  x <- lapply(1:4, function(k) helper_spd(3L, 100L + k))
  y <- c(0L, 0L, 1L, 1L)
  direct <- augment_cov_geodesic_mixup(x, y, n_aug = 1L, seed = 42L)
  expect_identical(replay_from_manifest(group[2:1, ], x, y)$cov, direct$cov)
  expect_length(replay_from_manifest(group, x, y, ratio_per_anchor = 2L)$cov, 8L)
  expect_error(replay_from_manifest(group, x, y, ratio_per_anchor = 1.5), "ratio_per_anchor")

  group$n_synthetic_per_anchor[2] <- 2L
  expect_error(replay_from_manifest(group, x, y, ratio_per_anchor = 2L),
               "n_synthetic_per_anchor")
  group$n_synthetic_per_anchor <- 0L
  expect_error(replay_from_manifest(group, x, y), "n_synthetic_per_anchor")
  group$method_code <- "R0"
  expect_length(replay_from_manifest(group, x, y, ratio_per_anchor = 2L)$cov, 0L)
  group$n_synthetic_per_anchor <- 1L
  expect_error(replay_from_manifest(group, x, y), "n_synthetic_per_anchor")
})

test_that("replay validates every row against the source trials", {
  csv <- tempfile(fileext = ".csv")
  helper_write_manifest(csv, "G2", 42L, 0:1, 2:3)
  g <- read_calibration_manifest(csv)
  unlink(csv)
  x <- rep(list(diag(2)), 4L)
  y <- c(0L, 0L, 1L, 1L)
  replay <- function(rows) replay_from_manifest(rows, x, y)
  expect_error(replay_from_manifest(g, x, rev(y)), "source_labels")
  expect_error(replay(transform(g, status = c("ok", "failed_match"))), "status")
  expect_error(replay(transform(g, method_seed = c(42L, 43L))), "method_seed")
  expect_error(replay(transform(g, real_seed = c(12L, 13L))), "real_seed")
  expect_error(replay(transform(g, method_seed = 1.5)), "method_seed")
  expect_error(replay(transform(g, method_seed = -1L)), "method_seed")
  expect_error(replay(transform(g, method_seed = NA_integer_)), "method_seed")
  expect_error(replay(transform(g, n_real_trials = c(2L, 3L))), "n_real_trials")
  expect_error(replay(transform(g, budget_per_class = 1L)), "budget_per_class")
  expect_error(replay(transform(g, class_label = 0L)), "one row per class")
  expect_error(replay(transform(g, n_synthetic_per_anchor = 1.2)), "n_synthetic_per_anchor")
  expect_error(replay(transform(g, resample_id = 0:1)), "exactly one")
  g$real_trial_ids[[2]] <- c(2L, 2L)
  expect_error(replay(g), "distinct")
  g$real_trial_ids[[2]] <- c(2L, 4L)
  expect_error(replay(g), "outside source range")
  g$real_trial_ids[[2]] <- c(2, 3.5)
  expect_error(replay(g), "real_trial_ids")
})

test_that("CSV input preserves all 64 seed bits and rejects malformed trial IDs", {
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv))
  seed <- "18446744073709551615"
  helper_write_manifest(csv, "G2", seed, 0:1, 2:3)
  g <- read_calibration_manifest(csv)
  expect_identical(g$method_seed, rep(seed, 2L))
  x <- lapply(1:4, function(k) helper_spd(3L, 100L + k))
  y <- c(0L, 0L, 1L, 1L)
  res <- replay_from_manifest(g, x, y)
  expect_identical(res$params$method_seed, seed)
  expect_identical(res$params$seed, .Machine$integer.max)
  direct <- augment_cov_geodesic_mixup(x, y, n_aug = 3L, seed = .Machine$integer.max)
  expect_identical(res$cov, direct$cov)
  g$method_seed[2] <- "18446744073709551614"
  expect_error(replay_from_manifest(g, x, y), "method_seed")
  lines <- readLines(csv)
  for (ids in c("[0.5, 1]", "[0, 1,]", "[0, bad]", "0, 1")) {
    writeLines(sub("[0, 1]", ids, lines, fixed = TRUE), csv)
    expect_error(read_calibration_manifest(csv), "real_trial_ids")
  }
})
