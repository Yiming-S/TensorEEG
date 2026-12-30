#' Master Controller for Physics-Constrained Tensor EEG Simulation
#'
#' @description
#' Orchestrates the entire simulation pipeline to generate a single session of EEG data.
#' This function integrates:
#' \enumerate{
#'   \item \strong{Spatial Geometry:} Generates sensor positions and a Laplacian-smoothed mixing matrix.
#'   \item \strong{Manifold Dynamics:} Computes trial-specific rotation matrices to simulate non-stationarity.
#'   \item \strong{Source Activity:} Generates task-related ERPs (Gabor) and background oscillations (VAR2).
#'   \item \strong{Artifact Injection:} Adds EOG, EMG, and Drift noise with precise SNR control.
#'   \item \strong{Closed-Loop SNR:} Calibrates gains before applying the class effects.
#' }
#'
#' @details
#' The simulation implements a class-dependent logic:
#' \itemize{
#'   \item \strong{Class 1:} Characterized by stronger task activation (amplitude 1.5x) and
#'     weaker background activity (amplitude 0.8x), simulating Event-Related Desynchronization (ERD) or strong ERPs.
#'   \item \strong{Class 0:} Baseline task activation (amplitude 1.0x) and normal background (1.0x).
#' }
#' The simulator calibrates each trial using its class 0 components.
#' It then applies the class gains to task and background alone. For
#' identical random draws, both classes have the same artifacts. Class 1
#' increases the task-to-background SNR by \code{20 * log10(1.5 / 0.8)}
#' (about 5.46 dB). All powers use \code{\link{calc_ac_power}}.
#'
#' @param n_trials Integer. Total number of trials to simulate.
#' @param n_time Integer. Number of time points per trial.
#' @param n_channels Integer. Number of EEG channels.
#' @param n_sources Integer. Number of latent sources.
#' @param fs Numeric. Sampling frequency in Hz, greater than 40 for the EMG filter.
#' @param snr_neural_db Numeric. Class 0 task-to-background SNR in dB.
#' @param snr_artifact_db Numeric. Class 0 neural-to-fast-artifact SNR in dB
#'   for trials with fast artifacts.
#' @param drift_power_ratio Numeric. Drift power divided by class 0 neural power.
#' @param target_freqs Numeric vector (optional). Specific peak frequencies for the VAR(2) background sources.
#'   If NULL, the default 8-20 Hz range is clipped below Nyquist as needed.
#' @param class_labels Integer vector (optional). A vector of length \code{n_trials} containing 0s and 1s.
#'   If NULL, defaults to alternating 0/1.
#' @param seed Integer (optional). If provided, sets RNG seed for reproducible simulation.
#' @param verbose Logical. If TRUE, prints simulation progress messages.
#'
#' @return A list containing the simulation results:
#' \describe{
#'   \item{\code{data}}{Numeric Array (n_time x n_channels x n_trials). The final simulated EEG tensor.}
#'   \item{\code{geometry}}{List. Contains sensor coordinates and the base mixing matrix.}
#'   \item{\code{audit}}{Data frame. Each row gives the trial, class, realized AC
#'     powers (\code{Task_Power}, \code{Background_Power}, \code{Neural_Power},
#'     \code{Fast_Artifact_Power}, \code{Drift_Power}) and the task-to-background
#'     and neural-to-fast-artifact SNRs in dB (\code{Realized_SNR_Neural},
#'     \code{Realized_SNR_Artifact}). Undefined ratios are \code{NA}.}
#'   \item{\code{labels}}{Integer vector. The class labels used for generation.}
#'   \item{\code{params}}{List. Metadata including sampling rate and source frequencies.}
#' }
#'
#' @importFrom stats rnorm rlnorm runif
#' @export
sim_eeg_master <- function(n_trials = 20, 
                           n_time = 500, 
                           n_channels = 64, 
                           n_sources = 10,
                           fs = 250,
                           snr_neural_db = 5,
                           snr_artifact_db = 0,
                           drift_power_ratio = 0.5, 
                           target_freqs = NULL,
                           class_labels = NULL,
                           seed = NULL,
                           verbose = TRUE) {
  if(!.is_whole_number(n_trials) || n_trials < 1) {
    stop("n_trials must be a positive integer.")
  }
  if(!.is_whole_number(n_time) || n_time < 1) {
    stop("n_time must be a positive integer.")
  }
  if(!.is_whole_number(n_channels) || n_channels < 1) {
    stop("n_channels must be a positive integer.")
  }
  if(!.is_whole_number(n_sources) || n_sources < 1) {
    stop("n_sources must be a positive integer.")
  }
  .check_artifact_fs(fs)
  if(!is.numeric(snr_neural_db) || length(snr_neural_db) != 1L || !is.finite(snr_neural_db)) {
    stop("snr_neural_db must be a single finite number.")
  }
  if(!is.numeric(snr_artifact_db) || length(snr_artifact_db) != 1L || !is.finite(snr_artifact_db)) {
    stop("snr_artifact_db must be a single finite number.")
  }
  if(!is.numeric(drift_power_ratio) || length(drift_power_ratio) != 1L || !is.finite(drift_power_ratio) || drift_power_ratio < 0) {
    stop("drift_power_ratio must be a single non-negative finite number.")
  }
  if(!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }
  
  n_trials <- as.integer(round(n_trials))
  n_time <- as.integer(round(n_time))
  n_channels <- as.integer(round(n_channels))
  n_sources <- as.integer(round(n_sources))
  
  if(!is.null(seed)) {
    if(!.is_whole_number(seed)) {
      stop("seed must be a single finite integer.")
    }
    set.seed(as.integer(round(seed)))
  }
  
  if(!is.numeric(target_freqs) && !is.null(target_freqs)) {
    stop("target_freqs must be NULL or a numeric vector of length n_sources.")
  }
  nyquist <- fs / 2
  if(is.null(target_freqs)) {
    lower <- min(8, nyquist * 0.25)
    upper <- min(20, nyquist * 0.9)
    if(lower <= 0 || upper <= 0 || lower >= upper) {
      stop("fs is too low for default target_freqs; please provide target_freqs in (0, fs/2).")
    }
    target_freqs <- stats::runif(n_sources, lower, upper)
  } else {
    if(length(target_freqs) != n_sources) {
      stop("target_freqs must have length n_sources.")
    }
    target_freqs <- as.numeric(target_freqs)
    if(any(!is.finite(target_freqs)) || any(target_freqs <= 0) || any(target_freqs >= nyquist)) {
      stop("target_freqs must contain finite values in (0, fs/2).")
    }
  }
  
  if(is.null(class_labels)) {
    class_labels <- rep(c(0L, 1L), length.out = n_trials)
  } else {
    if(!(is.numeric(class_labels) || is.integer(class_labels))) {
      stop("class_labels must be a numeric/integer vector containing only 0 and 1.")
    }
    if(length(class_labels) != n_trials) {
      stop("class_labels must have length n_trials.")
    }
    if(any(!is.finite(class_labels)) || any(abs(class_labels - round(class_labels)) >= .Machine$double.eps^0.5)) {
      stop("class_labels must only contain integer 0 and 1 values.")
    }
    class_labels <- as.integer(class_labels)
    if(any(is.na(class_labels)) || !all(class_labels %in% c(0L, 1L))) {
      stop("class_labels must only contain 0 and 1.")
    }
  }
  
  geo <- generate_geometry_mixing(n_channels, n_sources)
  A_base <- geo$A_base
  coords <- geo$coords_sens
  rotations <- generate_drift_rotations(n_sources, n_trials)
  var_system <- setup_var2_system(n_sources, fs, target_freqs)
  
  X_Tensor <- array(0, dim = c(n_time, n_channels, n_trials))
  audit_list <- vector("list", n_trials)
  
  if(verbose) {
    message(sprintf("Simulating %d trials...", n_trials))
  }
  for(k in seq_len(n_trials)) {
    if(verbose && (k %% 10L == 0L || k == n_trials)) {
      message(sprintf("  trial %d/%d", k, n_trials))
    }
    
    A_k <- A_base %*% rotations[[k]]
    
    tau <- rnorm(1, 0, 20)
    gamma <- rlnorm(1, 0, 0.1)
    S_task <- sim_source_task(n_time, n_sources, fs, tau_ms = tau, gamma = gamma)
    S_bg <- sim_source_var2(n_time, n_sources, var_system)

    # Calibrate the same baseline for either label. Recalibration after
    # applying the class gains would cancel the background attenuation.
    X_task <- S_task %*% t(A_k)
    X_bg <- S_bg %*% t(A_k)
    P_task <- calc_ac_power(X_task, fs)
    P_bg <- calc_ac_power(X_bg, fs)
    g_bg <- if (P_bg > 0) sqrt(P_task / P_bg) * 10^(-snr_neural_db / 20) else 0
    X_bg <- g_bg * X_bg
    X_neural <- X_task + X_bg
    P_ref <- calc_ac_power(X_neural, fs)

    arts <- sim_artifacts(n_time, n_channels, fs, coords)
    P_fast <- calc_ac_power(arts$N_fast, fs)
    P_drift <- calc_ac_power(arts$N_drift, fs)
    g_art <- if (P_fast > 0) sqrt(P_ref / P_fast) * 10^(-snr_artifact_db / 20) else 0
    g_drift <- if (P_drift > 0) sqrt(P_ref * drift_power_ratio / P_drift) else 0

    cls <- class_labels[k]
    P_bg <- g_bg^2 * P_bg
    P_neural <- P_ref
    if (cls == 1L) {
      X_neural <- 1.5 * X_task + 0.8 * X_bg
      P_task <- 1.5^2 * P_task
      P_bg <- 0.8^2 * P_bg
      P_neural <- calc_ac_power(X_neural, fs)
    }
    X_final <- X_neural + g_art * arts$N_fast + g_drift * arts$N_drift
    if (any(!is.finite(X_final))) stop("Non-finite EEG after SNR calibration.")
    X_Tensor[, , k] <- X_final

    P_fast <- g_art^2 * P_fast
    audit_list[[k]] <- data.frame(
      trial = k,
      class = cls,
      Realized_SNR_Neural = if (P_task > 0 && P_bg > 0) 10 * log10(P_task / P_bg) else NA_real_,
      Task_Power = P_task,
      Background_Power = P_bg,
      Neural_Power = P_neural,
      Fast_Artifact_Power = P_fast,
      Drift_Power = g_drift^2 * P_drift,
      Realized_SNR_Artifact = if (P_neural > 0 && P_fast > 0) 10 * log10(P_neural / P_fast) else NA_real_
    )
  }

  audit_df <- do.call(rbind, audit_list)
  
  return(list(
    data = X_Tensor,
    geometry = geo,
    audit = audit_df,
    labels = class_labels,
    params = list(fs = fs, target_freqs = target_freqs, seed = seed,
                  snr_neural_db = snr_neural_db, snr_artifact_db = snr_artifact_db,
                  drift_power_ratio = drift_power_ratio)
  ))
}
