#' Read a Calibration Manifest CSV
#'
#' @description
#' Reads the calibration manifest from the Python protocol driver in
#' the code archive for Shen (2026), \doi{10.3390/sym18121952}
#' (\code{scripts/protocol/manifest.py::write_manifest}; one row per
#' \code{(dataset, subject, budget, resample, method, class)}). The
#' manifest is the audit trail that lets a third party replay synthetic
#' covariances from the recorded seeds; this function loads it into R for
#' use with \code{\link{replay_from_manifest}}.
#'
#' @param path File path to a \code{calibration_manifest.csv}.
#' @return A \code{data.frame} with columns matching
#'   \code{scripts/protocol/manifest.py::CSV_COLUMNS}, including
#'   \code{real_trial_ids} parsed as a list-column of integer vectors.
#'   Seed columns containing values above the R integer limit remain
#'   decimal strings to preserve all digits.
#' @importFrom utils read.csv
#' @export
read_calibration_manifest <- function(path) {
  if (!file.exists(path)) stop("manifest file not found: ", path)
  # Reading 64-bit seeds as doubles can turn two different seeds into one.
  df <- utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
  required <- c("dataset", "subject", "budget_per_class", "resample_id",
                "method_code", "class_label", "n_real_trials",
                "real_trial_ids", "real_seed", "method_seed",
                "n_synthetic_per_anchor", "target_session_ids_used",
                "status", "notes")
  missing <- setdiff(required, names(df))
  if (length(missing) > 0L) {
    stop("manifest is missing required columns: ",
         paste(missing, collapse = ", "))
  }
  for (name in .manifest_numbers) {
    df[[name]] <- .manifest_integer(df[[name]], name)
  }
  df$real_trial_ids <- lapply(df$real_trial_ids, .parse_int_list_json)
  df
}


.manifest_numbers <- c("subject", "budget_per_class", "resample_id", "class_label",
                       "n_real_trials", "real_seed", "method_seed", "n_synthetic_per_anchor")

# Validate both CSV fields and caller-edited rows before any integer conversion.
.manifest_integer <- function(x, name) {
  seed <- name %in% c("real_seed", "method_seed")
  if (is.character(x)) {
    x <- trimws(x)
    if (anyNA(x) || any(!grepl("^-?[0-9]+([.]0+)?$", x))) {
      stop(name, " must contain integers.")
    }
    x <- sub("[.]0+$", "", x)
    x <- sub("^0+(?=[0-9])", "", x, perl = TRUE)
    if (seed && (any(nchar(x) > 10L) || any(as.numeric(x) > .Machine$integer.max))) {
      return(x)
    }
    x <- as.numeric(x)
  }
  if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)) || any(x != trunc(x))) {
    stop(name, " must contain finite integers.")
  }
  if (seed && any(x > .Machine$integer.max)) {
    if (any(x >= 2^53)) stop(name, " above 2^53 - 1 must be supplied as decimal text.")
    return(sprintf("%.0f", x))
  }
  if (any(abs(x) > .Machine$integer.max)) stop(name, " exceeds the R integer range.")
  as.integer(x)
}

# Reduce a decimal string one digit at a time, keeping every intermediate
# value exactly representable even when the complete seed exceeds 2^53.
.manifest_r_seed <- function(x) {
  if (is.integer(x)) return(x)
  remainder <- 0
  for (digit in utf8ToInt(x) - 48L) {
    remainder <- (10 * remainder + digit) %% 2^31
  }
  as.integer(remainder)
}

.parse_int_list_json <- function(s) {
  s <- trimws(s)
  if (is.na(s) || !startsWith(s, "[") || !endsWith(s, "]")) {
    stop("real_trial_ids must be a JSON list of integers.")
  }
  body <- trimws(substr(s, 2L, nchar(s) - 1L))
  if (!nzchar(body)) return(integer(0))
  ids <- trimws(strsplit(body, ",", fixed = TRUE)[[1L]])
  if (endsWith(body, ",") || any(!grepl("^-?(0|[1-9][0-9]*)$", ids))) {
    stop("real_trial_ids must be a JSON list of integers.")
  }
  .manifest_integer(as.numeric(ids), "real_trial_ids")
}


#' Replay Synthetic Covariance Stack From a Manifest Row Group
#'
#' @description
#' Reconstructs the synthetic covariance stack for one
#' \code{(dataset, subject, budget, resample, method)} cell of a
#' calibration manifest, using the per-method seed recorded in the
#' manifest and the source-session covariance list provided by the
#' caller. The R routines use R's random number generator. Replaying
#' the same seed in Python can produce different synthetic matrices.
#'
#' @details
#' The manifest is grouped by \code{(dataset, subject, budget,
#' resample, method)} into class-specific rows; this function takes one
#' such group, reads the recorded \code{real_trial_ids} per class to
#' assemble anchors from \code{source_cov_list}, and dispatches to the
#' appropriate augmentation routine
#' (\code{\link{augment_cov_riemannian}} for G0,
#' \code{\link{augment_cov_amplitude_matched_euclidean}} for E0,
#' \code{\link{augment_cov_empirical_tangent}} for G1, or
#' \code{\link{augment_cov_geodesic_mixup}} for G2). R0 returns an
#' empty synthetic stack. A0 requires unlabeled target covariances.
#'
#' Each class must have one successful row (\code{status = "ok"}).
#' Rows must agree on both seeds and the number of samples per anchor.
#' Trial IDs are distinct zero-based indices. Each row must match the
#' recorded trial count, class budget and source labels.
#'
#' A method seed above the R integer limit is reduced modulo \eqn{2^{31}}
#' for \code{set.seed()}. Provide seeds above \eqn{2^{53}-1} as decimal
#' text, as \code{read_calibration_manifest()} does.
#'
#' @param manifest_group A \code{data.frame} subset corresponding to a
#'   single \code{(dataset, subject, budget, resample, method)} cell.
#'   Typically obtained as a row group from
#'   \code{\link{read_calibration_manifest}}.
#' @param source_cov_list List of SPD source-session covariance
#'   matrices, indexed by trial id. The function selects elements by
#'   \code{real_trial_ids}.
#' @param source_labels Vector of source-session labels of length
#'   \code{length(source_cov_list)}.
#' @param ratio_per_anchor By default, use \code{n_synthetic_per_anchor}
#'   from the manifest. A positive integer overrides the recorded ratio
#'   for a new run. R0 always returns zero synthetic samples.
#' @param g0_sigma Tangent perturbation scale used by G0 (and as the
#'   amplitude-matching reference for E0). Default 0.15.
#' @param g1_sigma Empirical-tangent scale for G1. Default 0.15.
#' @param g2_beta_alpha Symmetric Beta concentration for G2. Default 1.
#'
#' @return A list with elements \code{cov} (synthetic stack),
#'   \code{labels}, \code{anchor}, \code{anchors_used} (the source
#'   covariances actually consumed by this cell), and \code{params}.
#'   \code{params$method_seed} records the original seed and
#'   \code{params$seed} the seed used by R for synthetic samples.
#' @seealso \code{\link{read_calibration_manifest}},
#'   \code{\link{audit_covariance_fidelity}}.
#' @export
replay_from_manifest <- function(manifest_group, source_cov_list,
                                 source_labels,
                                 ratio_per_anchor = NULL,
                                 g0_sigma = 0.15,
                                 g1_sigma = 0.15,
                                 g2_beta_alpha = 1.0) {
  if (!is.data.frame(manifest_group) || nrow(manifest_group) < 1L) {
    stop("manifest_group must be a non-empty data.frame.")
  }
  required <- c("dataset", "method_code", "status", "real_trial_ids", .manifest_numbers)
  missing <- setdiff(required, names(manifest_group))
  if (length(missing)) {
    stop("manifest is missing required columns: ", paste(missing, collapse = ", "))
  }
  for (name in .manifest_numbers) {
    manifest_group[[name]] <- .manifest_integer(manifest_group[[name]], name)
  }
  keys <- c("dataset", "subject", "budget_per_class", "resample_id", "method_code")
  cells <- unique(manifest_group[, keys])
  if (nrow(cells) != 1L || anyNA(cells) || !nzchar(trimws(cells$dataset))) {
    stop("manifest_group must contain exactly one ",
         "(dataset, subject, budget, resample, method) cell.")
  }
  method <- as.character(cells$method_code[1])
  if (method == "A0") {
    stop("A0 (Riemannian alignment) is transductive. Use ",
         "augment_cov_alignment_riemannian() with the unlabeled target covariances.")
  }
  if (!method %in% c("R0", "E0", "G0", "G1", "G2")) {
    stop("unknown method_code in manifest_group: ", method)
  }
  if (anyNA(manifest_group$status) || any(manifest_group$status != "ok")) {
    stop("manifest status must be 'ok' for every row.")
  }
  for (name in c("real_seed", "method_seed", "n_synthetic_per_anchor")) {
    values <- manifest_group[[name]]
    if (length(unique(values)) != 1L || any(startsWith(as.character(values), "-"))) {
      stop(name, " must be non-negative and identical across rows.")
    }
  }
  recorded_ratio <- manifest_group$n_synthetic_per_anchor[1L]
  if ((method == "R0") != (recorded_ratio == 0L)) {
    stop("n_synthetic_per_anchor must be zero for R0 and positive for augmentation.")
  }
  if (is.null(ratio_per_anchor)) ratio_per_anchor <- recorded_ratio
  if (method != "R0") {
    ratio_per_anchor <- .manifest_integer(ratio_per_anchor, "ratio_per_anchor")
    if (length(ratio_per_anchor) != 1L || ratio_per_anchor < 1L) {
      stop("ratio_per_anchor must be a positive integer.")
    }
  }
  if (!is.list(source_cov_list) || length(source_cov_list) != length(source_labels)) {
    stop("source_cov_list and source_labels must have equal length.")
  }
  source_labels <- .manifest_integer(source_labels, "source_labels")
  if (anyDuplicated(manifest_group$class_label)) {
    stop("manifest cell must contain exactly one row per class.")
  }
  rows <- manifest_group[order(manifest_group$class_label), , drop = FALSE]
  ids <- lapply(rows$real_trial_ids, .manifest_integer, name = "real_trial_ids")
  if (any(rows$n_real_trials < 1L) || any(lengths(ids) != rows$n_real_trials) ||
      any(rows$n_real_trials != rows$budget_per_class)) {
    stop("real_trial_ids count must match n_real_trials and budget_per_class.")
  }
  trial_ids <- unlist(ids, use.names = FALSE)
  if (any(trial_ids < 0L | trial_ids >= length(source_cov_list))) {
    stop("manifest real_trial_ids reference indices outside source range.")
  }
  if (anyDuplicated(trial_ids)) stop("manifest real_trial_ids must be distinct.")
  anchor_labels <- rep(rows$class_label, rows$n_real_trials)
  # The manifest uses zero-based indices. R uses one-based indices.
  if (any(source_labels[trial_ids + 1L] != anchor_labels)) {
    stop("source_labels do not match class_label for the recorded real_trial_ids.")
  }
  anchors <- source_cov_list[trial_ids + 1L]
  recorded_seed <- rows$method_seed[1L]
  if (method == "R0") {
    return(list(cov = list(), labels = integer(0), anchor = integer(0),
                anchors_used = anchors,
                params = list(method = "R0", method_seed = recorded_seed)))
  }
  method_seed <- .manifest_r_seed(recorded_seed)
  if (method == "G0") {
    res <- augment_cov_riemannian(anchors, n_aug = ratio_per_anchor,
                                   sigma = g0_sigma,
                                   labels = anchor_labels,
                                   seed = method_seed)
  } else if (method == "G1") {
    res <- augment_cov_empirical_tangent(anchors, anchor_labels,
                                          n_aug = ratio_per_anchor,
                                          sigma = g1_sigma,
                                          seed = method_seed)
  } else if (method == "G2") {
    res <- augment_cov_geodesic_mixup(anchors, anchor_labels,
                                       n_aug = ratio_per_anchor,
                                       beta_alpha = g2_beta_alpha,
                                       seed = method_seed)
  } else if (method == "E0") {
    res <- augment_cov_amplitude_matched_euclidean(
      anchors, n_aug = ratio_per_anchor,
      g0_sigma = g0_sigma,
      labels = anchor_labels,
      seed = method_seed)
  }
  res$params$method_seed <- recorded_seed
  res$anchors_used <- anchors
  res
}
