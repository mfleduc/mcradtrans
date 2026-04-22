# ThreeDSimulate_wrapper.R
# R wrapper for the Rcpp ThreeDSimulate function
# Provides input validation, sensible defaults, validation against the
# two-stream analytic formulas, path length distribution analysis,
# and irradiance profile plotting.
#
# Mirrors the structure of TwoStreamSimulate_wrapper.R so that both
# models have a consistent interface.
#
# Usage:
#   library(Rcpp)
#   sourceCpp("ThreeDSimulate.cpp")
#   source("ThreeDSimulate_wrapper.R")
#
#   # Basic run
#   result <- rte_3d(
#     opticalDepth = 2.0,
#     ssa          = 0.9,
#     asymmetry    = 0.85,
#     verbose      = TRUE
#   )
#
#   # Reproduce Figure A.1.3 from the paper
#   rte_3d_validate(opticalDepths = seq(0.5, 20, by = 0.5), g = 0.85)

# ==============================================================================
# Main simulation wrapper
# ==============================================================================
#' @useDynLib mcradtrans, .registration=TRUE
#' @importFrom Rcpp sourceCpp
NULL
#' 3D Monte Carlo Radiative Transfer Simulation
#'
#' Simulates photon transport through a horizontally infinite 3D layer
#' using the Henyey-Greenstein phase function. Returns reflection,
#' transmission, and absorption coefficients along with per-photon path
#' length data and an irradiance profile.
#'
#' @param Nphotons Integer. Number of photons. Default 10000.
#' @param opticalDepth Positive numeric. Optical depth of the layer.
#' @param mfp Positive numeric. Mean free path. Default 1.0.
#' @param ssa Numeric in [0,1]. Single scattering albedo. Default 1.0.
#' @param asymmetry Numeric in (-1,1). HG asymmetry parameter g.
#'   g=0 isotropic; g>0 forward scattering. Default 0.0.
#' @param sza Numeric in [0, pi/2). Solar zenith angle in radians.
#'   Default 0.0 (overhead sun).
#' @param nBins Integer. Number of optical depth bins for irradiance
#'   profile. Default 100.
#' @param scatteringProbs Character. Currently only
#'   \code{"Henyey-Greenstein"} is supported.
#' @param seed Optional integer seed for reproducibility.
#' @param verbose Logical. Print summary. Default FALSE.
#'
#' @return A list of class \code{"rte_3d_result"} with components:
#'   \describe{
#'     \item{\code{R}}{Reflection coefficient}
#'     \item{\code{T}}{Transmission coefficient}
#'     \item{\code{A}}{Absorption coefficient}
#'     \item{\code{RTA}}{Named numeric vector c(R=, T=, A=)}
#'     \item{\code{FDwnUp}}{2 x nBins matrix of normalized irradiance:
#'       row 1 = downward, row 2 = upward}
#'     \item{\code{bins}}{Optical depth bin centers for FDwnUp}
#'     \item{\code{distances}}{Per-photon total path lengths}
#'     \item{\code{displacements}}{Per-photon final tau_z positions}
#'     \item{\code{nSteps}}{Per-photon step counts}
#'     \item{\code{nPhotonsRemoved}}{Photons exceeding maxSteps}
#'     \item{\code{nEffective}}{Nphotons - nPhotonsRemoved}
#'     \item{\code{input}}{Validated input parameters}
#'   }
#'
#' @examples
#' \dontrun{
#' library(Rcpp)
#' sourceCpp("ThreeDSimulate.cpp")
#'
#' # Non-absorbing, isotropic, overhead sun
#' res <- rte_3d(
#'   Nphotons     = 10000,
#'   opticalDepth = 2.0,
#'   ssa          = 1.0,
#'   asymmetry    = 0.0,
#'   seed         = 42,
#'   verbose      = TRUE
#' )
#' sum(res$RTA)  # should be close to 1
#' }
#' @export
rte_3d <- function(Nphotons        = 10000L,
                   opticalDepth    = 1.0,
                   mfp             = 1.0,
                   ssa             = 1.0,
                   asymmetry       = 0.0,
                   sza             = 0.0,
                   nBins           = 100L,
                   scatteringProbs = "Henyey-Greenstein",
                   seed            = NULL,
                   verbose         = FALSE) {

  # --- Validation ---
  Nphotons <- as.integer(Nphotons)
  if (length(Nphotons) != 1 || is.na(Nphotons) || Nphotons < 1L)
    stop("'Nphotons' must be a positive integer.")
  if (Nphotons < 100L)
    warning("'Nphotons' < 100. Results will have high variance.")

  if (!is.numeric(opticalDepth) || length(opticalDepth) != 1 ||
      is.na(opticalDepth) || opticalDepth <= 0)
    stop("'opticalDepth' must be a single positive number.")

  if (!is.numeric(mfp) || length(mfp) != 1 || is.na(mfp) || mfp <= 0)
    stop("'mfp' must be a single positive number.")

  if (!is.numeric(ssa) || length(ssa) != 1 ||
      is.na(ssa) || ssa < 0 || ssa > 1)
    stop("'ssa' must be a single number in [0, 1].")

  if (!is.numeric(asymmetry) || length(asymmetry) != 1 ||
      is.na(asymmetry) || asymmetry <= -1 || asymmetry >= 1)
    stop("'asymmetry' must be a single number in (-1, 1).")

  if (!is.numeric(sza) || length(sza) != 1 ||
      is.na(sza) || sza < 0 || sza >= pi / 2)
    stop("'sza' must be a single number in [0, pi/2).")

  nBins <- as.integer(nBins)
  if (length(nBins) != 1 || is.na(nBins) || nBins < 2L)
    stop("'nBins' must be an integer >= 2.")

  if (!is.character(scatteringProbs) ||
      length(scatteringProbs) != 1)
    stop("'scatteringProbs' must be a character string.")

  if (scatteringProbs != "Henyey-Greenstein")
    warning("Only 'Henyey-Greenstein' is currently supported. ",
            "Falling back to HG.")

  # Warn about potentially slow simulations
  maxSteps <- max(10L, ceiling(1e3 * opticalDepth / mfp))
  if (maxSteps > 5e4)
    warning(sprintf(
      "maxSteps = %d may make this simulation slow. ",
      "Consider increasing mfp or reducing opticalDepth.",
      maxSteps
    ))

  if (!is.null(seed)) set.seed(as.integer(seed))

  # --- Call C++ ---
  cpp_input <- list(
    Nphotons        = Nphotons,
    opticalDepth    = opticalDepth,
    mfp             = mfp,
    ssa             = ssa,
    asymmetry       = asymmetry,
    sza             = sza,
    nBins           = nBins,
    scatteringProbs = scatteringProbs
  )

  raw <- ThreeDSimulate(cpp_input)

  # --- Post-run warnings ---
  frac_removed <- raw$nPhotonsRemoved / Nphotons
  if (frac_removed > 0.05)
    warning(sprintf(
      "%.1f%% of photons (%d of %d) were removed due to exceeding ",
      "maxSteps. Results may be unreliable.",
      100 * frac_removed, raw$nPhotonsRemoved, Nphotons
    ))

  rta_sum <- sum(raw$RTA)
  if (abs(rta_sum - 1.0) > 0.01)
    warning(sprintf(
      "R + T + A = %.4f (expected 1.0). Check for numerical issues.",
      rta_sum
    ))

  # --- Assemble result ---
  rta_named <- setNames(raw$RTA, c("R", "T", "A"))

  result <- list(
    R               = raw$RTA[1],
    T               = raw$RTA[2],
    A               = raw$RTA[3],
    RTA             = rta_named,
    FDwnUp          = raw$FDwnUp,
    bins            = raw$bins,
    distances       = raw$distances,
    displacements   = raw$displacements,
    nSteps          = raw$nSteps,
    nPhotonsRemoved = raw$nPhotonsRemoved,
    nEffective      = Nphotons - raw$nPhotonsRemoved,
    input           = cpp_input,
    errCode         = raw$errCode
  )
  class(result) <- "rte_3d_result"

  if (verbose) print(result)
  invisible(result)
}

# ==============================================================================
# S3 methods
# ==============================================================================

#' @export
print.rte_3d_result <- function(x, ...) {
  cat("=== 3D Radiative Transfer Simulation Result ===\n\n")
  cat(sprintf("  Photons: %d  (effective: %d, removed: %d)\n",
              x$input$Nphotons, x$nEffective, x$nPhotonsRemoved))
  cat(sprintf(
    "  Optical depth: %.4f  |  mfp: %.4f  |  SSA: %.4f  |  g: %.4f  |  SZA: %.1f deg\n",
    x$input$opticalDepth, x$input$mfp,
    x$input$ssa, x$input$asymmetry,
    x$input$sza * 180 / pi
  ))
  cat("\n")
  cat(sprintf("  Reflection   (R): %.6f\n", x$R))
  cat(sprintf("  Transmission (T): %.6f\n", x$T))
  cat(sprintf("  Absorption   (A): %.6f\n", x$A))
  cat(sprintf("  R + T + A:        %.6f\n", sum(x$RTA)))
  invisible(x)
}

#' @export
summary.rte_3d_result <- function(object, ...) {
  print(object)

  refl_idx <- which(object$displacements < 0 & object$nSteps > 0)
  xmit_idx <- which(object$displacements >= object$input$opticalDepth &
                      object$nSteps > 0)

  if (length(refl_idx) > 0) {
    cat(sprintf("\n  Reflected photons (%d):\n", length(refl_idx)))
    cat(sprintf("    Path length: mean=%.3f, sd=%.3f\n",
                mean(object$distances[refl_idx]),
                sd(object$distances[refl_idx])))
    cat(sprintf("    Steps:       mean=%.1f, max=%d\n",
                mean(object$nSteps[refl_idx]),
                max(object$nSteps[refl_idx])))
  }
  if (length(xmit_idx) > 0) {
    excess <- object$distances[xmit_idx] - object$input$opticalDepth
    cat(sprintf("\n  Transmitted photons (%d):\n", length(xmit_idx)))
    cat(sprintf("    Path length: mean=%.3f, sd=%.3f\n",
                mean(object$distances[xmit_idx]),
                sd(object$distances[xmit_idx])))
    cat(sprintf("    Excess path: mean=%.3f, sd=%.3f\n",
                mean(excess[excess > 0]), sd(excess[excess > 0])))
    cat(sprintf("    Steps:       mean=%.1f, max=%d\n",
                mean(object$nSteps[xmit_idx]),
                max(object$nSteps[xmit_idx])))
  }
  invisible(object)
}

# ==============================================================================
# Validation: compare 3D to two-stream analytic results
# (Reproduces Figures A.1.2 and A.1.3 from the paper)
# ==============================================================================

#' Validate 3D simulation against two-stream analytic R and T
#'
#' Runs both the 3D Monte Carlo simulation and the two-stream analytic
#' formulas over a range of optical depths and plots the comparison.
#' Reproduces Figure A.1.3 from the ATOC 5235 report.
#'
#' @param opticalDepths Numeric vector of optical depths. Default
#'   \code{seq(0.5, 20, by = 0.5)}.
#' @param g Numeric. Asymmetry parameter. Default 0.85.
#' @param ssa Numeric. Single scattering albedo. Default 1.0.
#' @param sza Numeric. Solar zenith angle in radians. Default 0.0.
#' @param Nphotons Integer. Photons per simulation. Default 10000.
#' @param plot Logical. Plot results. Default TRUE.
#' @param ... Additional arguments passed to \code{rte_3d}.
#'
#' @return A data frame with columns: opticalDepth, R_3d, T_3d,
#'   R_2stream, T_2stream.
#' @export
rte_3d_validate <- function(opticalDepths = seq(0.5, 20, by = 0.5),
                            g             = 0.85,
                            ssa           = 1.0,
                            sza           = 0.0,
                            Nphotons      = 10000L,
                            plot          = TRUE,
                            ...) {

  # Two-stream analytic formulas (non-absorbing only)
  two_stream_R <- function(tau, g) (1-g)*tau / (2 + (1-g)*tau)
  two_stream_T <- function(tau, g) 2 / (2 + (1-g)*tau)

  rows <- lapply(opticalDepths, function(tau) {
    res <- rte_3d(
      Nphotons     = Nphotons,
      opticalDepth = tau,
      ssa          = ssa,
      asymmetry    = g,
      sza          = sza,
      ...
    )
    data.frame(
      opticalDepth = tau,
      R_3d         = res$R,
      T_3d         = res$T,
      R_2stream    = if (abs(ssa - 1) < 1e-10) two_stream_R(tau, g) else NA,
      T_2stream    = if (abs(ssa - 1) < 1e-10) two_stream_T(tau, g) else NA
    )
  })

  df <- do.call(rbind, rows)
  rownames(df) <- NULL

  if (plot) {
    old_par <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    on.exit(par(old_par))

    sza_deg <- round(sza * 180 / pi, 1)

    # Reflectance
    y_range <- range(c(df$R_3d, df$R_2stream), na.rm = TRUE)
    plot(df$opticalDepth, df$R_3d,
         pch = 15, col = "blue",
         xlab = "Optical depth", ylab = "R",
         main = sprintf("Reflectance  g=%.2f, SSA=%.2f, SZA=%g\u00b0",
                        g, ssa, sza_deg),
         ylim = y_range)
    if (!all(is.na(df$R_2stream)))
      lines(df$opticalDepth, df$R_2stream, col = "blue", lwd = 2)
    legend("bottomright",
           legend = c("3D MC", "2-stream analytic"),
           col = "blue", pch = c(15, NA), lty = c(NA, 1), lwd = c(NA, 2),
           cex = 0.8)

    # Transmittance
    y_range <- range(c(df$T_3d, df$T_2stream), na.rm = TRUE)
    plot(df$opticalDepth, df$T_3d,
         pch = 16, col = "red",
         xlab = "Optical depth", ylab = "T",
         main = sprintf("Transmittance  g=%.2f, SSA=%.2f, SZA=%g\u00b0",
                        g, ssa, sza_deg),
         ylim = y_range)
    if (!all(is.na(df$T_2stream)))
      lines(df$opticalDepth, df$T_2stream, col = "red", lwd = 2)
    legend("topright",
           legend = c("3D MC", "2-stream analytic"),
           col = "red", pch = c(16, NA), lty = c(NA, 1), lwd = c(NA, 2),
           cex = 0.8)
  }

  df
}

# ==============================================================================
# Path length distribution analysis
# (Parallels the two-stream functions but works on rte_3d_result objects)
# ==============================================================================

#' Fit Gamma distribution to 3D path lengths at a given step count
#'
#' Extracts path lengths for photons reflected or transmitted at exactly
#' \code{n} steps and fits a Gamma distribution. For reflected photons
#' the distribution should approach Gamma(n, 1) for thick clouds
#' (Figure 3.1.1 in the paper).
#'
#' @param result An \code{rte_3d_result} object.
#' @param n Integer. Step count to subset on.
#' @param type Character. "reflected" or "transmitted".
#' @return A list with shape, rate, n_photons, theoretical_shape,
#'   and raw distances.
#' @export
fit_path_length_gamma_3d <- function(result, n, type = "reflected") {
  if (!inherits(result, "rte_3d_result"))
    stop("'result' must be an rte_3d_result object.")

  type <- match.arg(type, c("reflected", "transmitted"))

  if (type == "reflected") {
    idx   <- which(result$displacements < 0 & result$nSteps == n)
    dists <- result$distances[idx]
  } else {
    idx   <- which(result$displacements >= result$input$opticalDepth &
                     result$nSteps == n)
    dists <- result$distances[idx] - result$input$opticalDepth
    dists <- dists[dists > 0]
  }

  if (length(dists) < 10) {
    warning(sprintf("Only %d photons at step n=%d for %s. ",
                    length(dists), n, type),
            "Gamma fit may be unreliable.")
    return(list(shape = NA, rate = NA, n_photons = length(dists),
                theoretical_shape = n, distances = dists))
  }

  m <- mean(dists)
  v <- var(dists)
  shape_mom <- m^2 / v
  rate_mom  <- m  / v

  if (requireNamespace("MASS", quietly = TRUE)) {
    fit <- tryCatch(
      MASS::fitdistr(dists, "gamma"),
      error = function(e) NULL
    )
    if (!is.null(fit))
      return(list(shape     = fit$estimate["shape"],
                  rate      = fit$estimate["rate"],
                  n_photons = length(dists),
                  theoretical_shape = n,
                  distances = dists))
  }

  list(shape = shape_mom, rate = rate_mom,
       n_photons = length(dists), theoretical_shape = n,
       distances = dists)
}

#' Compare 3D reflected path length CDFs to Gamma(n,1) reference
#'
#' Reproduces Figure 3.1.1 from the ATOC 5235 report: empirical CDFs
#' of reflected photon path lengths at step n compared to the Gamma(n,1)
#' limiting distribution.
#'
#' @param result An \code{rte_3d_result} object.
#' @param n_max Integer. Maximum step count to examine. Default 5.
#' @param plot Logical. Plot CDF comparisons. Default TRUE.
#' @return A data frame with columns: n, ks_stat, n_photons.
#' @export
compare_gamma_cdfs_3d <- function(result, n_max = 5, plot = TRUE) {

  rows <- lapply(seq_len(n_max), function(n) {
    idx   <- which(result$displacements < 0 & result$nSteps == n)
    dists <- result$distances[idx]
    if (length(dists) < 5)
      return(data.frame(n = n, ks_stat = NA_real_,
                        n_photons = length(dists)))
    ks <- ks.test(dists, "pgamma", shape = n, rate = 1)
    data.frame(n = n, ks_stat = ks$statistic,
               n_photons = length(dists))
  })

  df <- do.call(rbind, rows)
  rownames(df) <- NULL

  if (plot && any(!is.na(df$ks_stat))) {
    valid_n <- df$n[!is.na(df$ks_stat)]
    nc      <- min(length(valid_n), 3)
    nr      <- ceiling(length(valid_n) / nc)
    old_par <- par(mfrow = c(nr, nc), mar = c(4, 4, 3, 1))
    on.exit(par(old_par))

    for (n in valid_n) {
      idx   <- which(result$displacements < 0 & result$nSteps == n)
      dists <- result$distances[idx]
      x_max <- max(dists) * 1.1
      x_seq <- seq(0, x_max, length.out = 500)

      plot(ecdf(dists),
           main = sprintf("3D reflected  n=%d  (z=%.1f, g=%.2f)",
                          n, result$input$opticalDepth,
                          result$input$asymmetry),
           xlab = "Path length (mean free paths)",
           ylab = "CDF", col = "steelblue", lwd = 1.5)
      lines(x_seq, pgamma(x_seq, shape = n, rate = 1),
            col = "red", lwd = 2, lty = 2)
      legend("bottomright",
             legend = c(sprintf("Empirical (n=%d)", n),
                        sprintf("Gamma(%d,1)", n)),
             col = c("steelblue", "red"),
             lty = c(1, 2), lwd = c(1.5, 2), cex = 0.8)
    }
  }

  df
}

# ==============================================================================
# Irradiance profile: reproduces Bohren & Clothiaux Figure 6.10
# ==============================================================================

#' Plot 3D irradiance profile
#'
#' Plots the downward and upward irradiance as a function of optical
#' depth alongside the two-stream result. Reproduces Figure A.2.1 from
#' the ATOC 5235 report (recreation of Bohren & Clothiaux Fig 6.10).
#'
#' @param result An \code{rte_3d_result} object.
#' @param two_stream_result Optional \code{two_stream_result} object
#'   from a matching two-stream simulation, for comparison.
#' @param normalize Logical. Normalize by top-of-layer downward flux.
#'   Default TRUE.
#' @export
plot_irradiance_3d <- function(result,
                               two_stream_result = NULL,
                               normalize         = TRUE) {
  bins  <- result$bins
  FDown <- result$FDwnUp["down", ]
  FUp   <- result$FDwnUp["up",   ]

  if (normalize) {
    scale <- FDown[1]
    if (scale > 0) { FDown <- FDown / scale; FUp <- FUp / scale }
    ylab <- "Normalized irradiance"
  } else {
    ylab <- "Irradiance (photon fraction)"
  }

  all_vals <- c(FDown, FUp)
  if (!is.null(two_stream_result)) {
    fd2 <- two_stream_result$FDwnUp["down", ]
    fu2 <- two_stream_result$FDwnUp["up",   ]
    if (normalize && fd2[1] > 0) { fd2 <- fd2 / fd2[1]; fu2 <- fu2 / fd2[1] }
    all_vals <- c(all_vals, fd2, fu2)
  }
  x_range <- range(all_vals, na.rm = TRUE)

  plot(FDown, bins, type = "l", col = "blue", lwd = 2,
       xlim = x_range, ylim = rev(range(bins)),
       xlab = ylab, ylab = "Optical depth",
       main = sprintf(
         "Irradiance profile (z=%.1f, g=%.2f, SSA=%.2f, SZA=%.0f\u00b0)",
         result$input$opticalDepth, result$input$asymmetry,
         result$input$ssa, result$input$sza * 180 / pi
       ))
  lines(FUp, bins, col = "red", lwd = 2)

  legend_labels <- c("3D down", "3D up")
  legend_cols   <- c("blue", "red")
  legend_lty    <- c(1, 1)
  legend_lwd    <- c(2, 2)

  if (!is.null(two_stream_result)) {
    lines(fd2, two_stream_result$bins, col = "blue", lwd = 2, lty = 2)
    lines(fu2, two_stream_result$bins, col = "red",  lwd = 2, lty = 2)
    legend_labels <- c(legend_labels, "2-stream down", "2-stream up")
    legend_cols   <- c(legend_cols,   "blue", "red")
    legend_lty    <- c(legend_lty,    2, 2)
    legend_lwd    <- c(legend_lwd,    2, 2)
  }

  legend("bottomright", legend = legend_labels,
         col = legend_cols, lty = legend_lty, lwd = legend_lwd,
         cex = 0.8)
}

# ==============================================================================
# Ensemble and sensitivity helpers
# (Parallel the wrappers from TwoStreamSimulate_wrapper.R)
# ==============================================================================

#' Run an ensemble of 3D simulations over a parameter grid
#'
#' @param params Data frame with columns matching arguments of
#'   \code{rte_3d}: \code{opticalDepth}, \code{mfp}, \code{ssa},
#'   \code{asymmetry}, \code{sza}.
#' @param Nphotons Integer. Photons per simulation. Default 10000.
#' @param verbose Logical. Print progress. Default FALSE.
#' @param ... Additional arguments passed to \code{rte_3d}.
#' @return Data frame with input columns plus R, T, A, nPhotonsRemoved.
#' @export
rte_3d_ensemble <- function(params, Nphotons = 10000L,
                            verbose = FALSE, ...) {
  if (!is.data.frame(params))
    stop("'params' must be a data frame.")

  valid_cols <- c("opticalDepth", "mfp", "ssa", "asymmetry", "sza")
  unknown    <- setdiff(names(params), valid_cols)
  if (length(unknown) > 0)
    warning("Unknown parameter columns ignored: ",
            paste(unknown, collapse = ", "))

  n   <- nrow(params)
  out <- vector("list", n)

  for (i in seq_len(n)) {
    if (verbose) cat(sprintf("Running simulation %d of %d...\n", i, n))
    args <- list(Nphotons = Nphotons)
    for (col in intersect(names(params), valid_cols))
      args[[col]] <- params[[col]][i]
    args <- c(args, list(...))
    out[[i]] <- tryCatch(
      do.call(rte_3d, args),
      error = function(e) {
        warning(sprintf("Simulation %d failed: %s", i,
                        conditionMessage(e)))
        NULL
      }
    )
  }

  rows <- lapply(seq_len(n), function(i) {
    if (is.null(out[[i]]))
      return(data.frame(R = NA_real_, T = NA_real_, A = NA_real_,
                        nPhotonsRemoved = NA_integer_))
    data.frame(R               = out[[i]]$R,
               T               = out[[i]]$T,
               A               = out[[i]]$A,
               nPhotonsRemoved = out[[i]]$nPhotonsRemoved)
  })

  result_df           <- cbind(params, do.call(rbind, rows))
  rownames(result_df) <- NULL
  result_df
}

#' Sensitivity analysis over a single parameter (3D model)
#'
#' @param param Character. Parameter to vary: one of
#'   \code{"opticalDepth"}, \code{"mfp"}, \code{"ssa"},
#'   \code{"asymmetry"}, \code{"sza"}.
#' @param values Numeric vector. Values to use.
#' @param Nphotons Integer. Photons per simulation.
#' @param ... Fixed values for other parameters.
#' @return Data frame with the varied parameter and R, T, A columns.
#' @export
rte_3d_sensitivity <- function(param, values, Nphotons = 10000L, ...) {
  valid_params <- c("opticalDepth", "mfp", "ssa", "asymmetry", "sza")
  if (!param %in% valid_params)
    stop("'param' must be one of: ", paste(valid_params, collapse = ", "))
  if (!is.numeric(values) || length(values) < 1)
    stop("'values' must be a non-empty numeric vector.")

  fixed_args <- list(...)
  rows <- lapply(values, function(v) {
    args          <- fixed_args
    args[[param]] <- v
    args$Nphotons <- Nphotons
    res <- tryCatch(do.call(rte_3d, args), error = function(e) NULL)
    if (is.null(res))
      return(data.frame(R = NA_real_, T = NA_real_, A = NA_real_))
    data.frame(R = res$R, T = res$T, A = res$A)
  })

  result_df           <- cbind(setNames(data.frame(values), param),
                               do.call(rbind, rows))
  rownames(result_df) <- NULL
  result_df
}
