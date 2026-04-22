# TwoStreamSimulate_wrapper.R
# R wrapper for the Rcpp TwoStreamSimulate function
# Includes input validation, analytic R/T formulas for verification,
# path length distribution fitting, and plotting utilities.
#
# Usage:
#   library(Rcpp)
#   sourceCpp("TwoStreamSimulate.cpp")
#   source("TwoStreamSimulate_wrapper.R")
#
#   result <- two_stream_simulate(
#     opticalDepth = 2.0,
#     ssa          = 1.0,
#     asymmetry    = 0.0,
#     verbose      = TRUE
#   )
#
#   # Compare with analytic results
#   two_stream_validate(opticalDepths = seq(0.5, 10, by = 0.5), g = 0.0)

# ==============================================================================
# Main simulation wrapper
# ==============================================================================
#' @useDynLib mcradtrans, .registration=TRUE
#' @importFrom Rcpp sourceCpp
NULL
#' Two-Stream Monte Carlo Radiative Transfer Simulation
#'
#' Simulates photon transport through a plane-parallel layer using the
#' two-stream approximation. Photons travel only in the vertical direction
#' (up or down). Returns reflection, transmission, and absorption
#' coefficients along with per-photon path length data and an irradiance
#' profile for validation and path length distribution analysis.
#'
#' @param Nphotons Integer. Number of photons. Default 10000.
#' @param opticalDepth Positive numeric. Optical depth of the layer.
#' @param mfp Positive numeric. Mean free path. Default 1.0.
#' @param ssa Numeric in [0,1]. Single scattering albedo. Default 1.0
#'   (non-absorbing).
#' @param asymmetry Numeric in (-1,1). Henyey-Greenstein asymmetry
#'   parameter g. g=0 gives isotropic (equal forward/backward) scattering.
#'   Default 0.0.
#' @param nBins Integer. Number of optical depth bins for the irradiance
#'   profile. Default 100.
#' @param seed Optional integer seed for reproducibility.
#' @param verbose Logical. Print summary. Default FALSE.
#'
#' @return A list of class \code{"two_stream_result"} with components:
#'   \describe{
#'     \item{\code{R}}{Reflection coefficient}
#'     \item{\code{T}}{Transmission coefficient}
#'     \item{\code{A}}{Absorption coefficient}
#'     \item{\code{RTA}}{Named numeric vector c(R=, T=, A=)}
#'     \item{\code{FDwnUp}}{2 x nBins matrix: row 1 = downward irradiance,
#'       row 2 = upward irradiance, normalized by Nphotons}
#'     \item{\code{bins}}{Optical depth bin centers for FDwnUp}
#'     \item{\code{distances}}{Per-photon total path lengths}
#'     \item{\code{displacements}}{Per-photon final vertical positions}
#'     \item{\code{nSteps}}{Per-photon step counts}
#'     \item{\code{nPhotonsRemoved}}{Photons exceeding maxSteps}
#'     \item{\code{nEffective}}{Nphotons - nPhotonsRemoved}
#'     \item{\code{input}}{Validated input parameters}
#'   }
#'
#' @examples
#' \dontrun{
#' # Non-absorbing isotropic case -- compare to analytic R and T
#' res <- two_stream_simulate(
#'   opticalDepth = 2.0,
#'   ssa          = 1.0,
#'   asymmetry    = 0.0,
#'   seed         = 42,
#'   verbose      = TRUE
#' )
#'
#' # Analytic values for ssa=1, g=0:
#' # R = tau / (2 + tau),  T = 2 / (2 + tau)
#' tau <- 2.0
#' cat("Analytic R:", tau / (2 + tau), "\n")
#' cat("Analytic T:", 2 / (2 + tau), "\n")
#' }
#' @export
two_stream_simulate <- function(Nphotons     = 10000L,
                                opticalDepth = 1.0,
                                mfp          = 1.0,
                                ssa          = 0.99,
                                asymmetry    = 0.0,
                                nBins        = 100L,
                                seed         = NULL,
                                verbose      = FALSE) {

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

  nBins <- as.integer(nBins)
  if (length(nBins) != 1 || is.na(nBins) || nBins < 2L)
    stop("'nBins' must be an integer >= 2.")

  if (!is.null(seed)) set.seed(as.integer(seed))

  # --- Call C++ ---
  cpp_input <- list(
    Nphotons     = Nphotons,
    opticalDepth = opticalDepth,
    mfp          = mfp,
    ssa          = ssa,
    asymmetry    = asymmetry,
    nBins        = nBins
  )

  raw <- TwoStreamSimulate(cpp_input)

  # --- Warnings ---
  frac_removed <- raw$nPhotonsRemoved / Nphotons
  if (frac_removed > 0.05)
    warning(sprintf(
      "%.1f%% of photons removed (exceeded maxSteps). Results may be ",
      "unreliable. Try reducing opticalDepth or increasing mfp.",
      100 * frac_removed
    ))

  rta_sum <- sum(raw$RTA)
  if (abs(rta_sum - 1.0) > 0.01)
    warning(sprintf(
      "R + T + A = %.4f (expected 1.0). Check for numerical issues.",
      rta_sum
    ))

  # --- Assemble result ---
  rta_named    <- setNames(raw$RTA, c("R", "T", "A"))
  rownames(raw$FDwnUp) <- c("down", "up")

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
  class(result) <- "two_stream_result"

  if (verbose) print(result)
  invisible(result)
}

# ==============================================================================
# S3 methods
# ==============================================================================

#' @export
print.two_stream_result <- function(x, ...) {
  cat("=== Two-Stream Radiative Transfer Result ===\n\n")
  cat(sprintf("  Photons: %d  (effective: %d, removed: %d)\n",
              x$input$Nphotons, x$nEffective, x$nPhotonsRemoved))
  cat(sprintf("  Optical depth: %.4f  |  mfp: %.4f  |  SSA: %.4f  |  g: %.4f\n",
              x$input$opticalDepth, x$input$mfp,
              x$input$ssa, x$input$asymmetry))
  cat("\n")
  cat(sprintf("  Reflection   (R): %.6f\n", x$R))
  cat(sprintf("  Transmission (T): %.6f\n", x$T))
  cat(sprintf("  Absorption   (A): %.6f\n", x$A))
  cat(sprintf("  R + T + A:        %.6f\n", sum(x$RTA)))

  # Compare to analytic if ssa == 1
  if (abs(x$input$ssa - 1.0) < 1e-10) {
    tau <- x$input$opticalDepth
    g   <- x$input$asymmetry
    R_th <- two_stream_R(tau, g)
    T_th <- two_stream_T(tau, g)
    cat(sprintf("\n  Analytic R: %.6f  (error: %+.2e)\n",
                R_th, x$R - R_th))
    cat(sprintf("  Analytic T: %.6f  (error: %+.2e)\n",
                T_th, x$T - T_th))
  }
  invisible(x)
}

#' @export
summary.two_stream_result <- function(object, ...) {
  print(object)

  # Path length summary for non-absorbed photons
  refl_idx <- which(object$displacements < 0 & object$nSteps > 0)
  xmit_idx <- which(object$displacements >= object$input$opticalDepth &
                      object$nSteps > 0)

  if (length(refl_idx) > 0) {
    cat(sprintf("\n  Reflected photons (%d):\n", length(refl_idx)))
    cat(sprintf("    Path length: mean=%.3f, sd=%.3f\n",
                mean(object$distances[refl_idx]),
                sd(object$distances[refl_idx])))
    cat(sprintf("    Steps: mean=%.1f, max=%d\n",
                mean(object$nSteps[refl_idx]),
                max(object$nSteps[refl_idx])))
  }
  if (length(xmit_idx) > 0) {
    cat(sprintf("\n  Transmitted photons (%d):\n", length(xmit_idx)))
    excess <- object$distances[xmit_idx] - object$input$opticalDepth
    cat(sprintf("    Path length: mean=%.3f, sd=%.3f\n",
                mean(object$distances[xmit_idx]),
                sd(object$distances[xmit_idx])))
    cat(sprintf("    Excess path length: mean=%.3f, sd=%.3f\n",
                mean(excess), sd(excess)))
    cat(sprintf("    Steps: mean=%.1f, max=%d\n",
                mean(object$nSteps[xmit_idx]),
                max(object$nSteps[xmit_idx])))
  }
  invisible(object)
}

# ==============================================================================
# Analytic formulas (non-absorbing case, ssa = 1)
# ==============================================================================

#' Analytic two-stream reflectance
#'
#' From the two-stream approximation (Bohren & Clothiaux Eq. A.1.1):
#' R = (1-g)*tau / (2 + (1-g)*tau)
#'
#' @param tau Numeric. Optical depth.
#' @param g Numeric. Asymmetry parameter. Default 0.
#' @return Numeric reflectance.
#' @export
two_stream_R <- function(tau, g = 0) {
  (1 - g) * tau / (2 + (1 - g) * tau)
}

#' Analytic two-stream transmittance
#'
#' T = 2 / (2 + (1-g)*tau)
#'
#' @param tau Numeric. Optical depth.
#' @param g Numeric. Asymmetry parameter. Default 0.
#' @return Numeric transmittance.
#' @export
two_stream_T <- function(tau, g = 0) {
  2 / (2 + (1 - g) * tau)
}

#' Analytic path length CDF for reflected photons at step 2 (Eq. 2.2.8)
#'
#' P(T2 <= x | reflected) for the isotropic two-stream case (g=0).
#'
#' @param x Numeric vector of path length values.
#' @param z Optical depth of the cloud.
#' @return Numeric vector of CDF values.
#' @export
two_stream_refl_cdf_step2 <- function(x, z) {
  w   <- pmin(x / 2, z)
  cdf <- (2 / (1 - exp(-2 * z))) * ((1 - exp(-2 * w)) / 2 - w * exp(-x))
  pmax(0, pmin(1, cdf))
}

#' Analytic path length CDF for transmitted photons at step 2 (Eq. 2.2.11)
#'
#' P(T2 <= x | transmitted) = (1 - exp(z - x)) for x > z, zero otherwise.
#'
#' @param x Numeric vector of path length values.
#' @param z Optical depth of the cloud.
#' @return Numeric vector of CDF values.
#' @export
two_stream_xmit_cdf_step2 <- function(x, z) {
  cdf <- ifelse(x > z, 1 - exp(z - x), 0)
  pmax(0, pmin(1, cdf))
}

#' Analytic expected photon position after step 1 (Eq. 2.3.5)
#'
#' E[S1] = (1 - (z+1)*exp(-z)) / (1 - exp(-z))
#'
#' @param z Numeric. Optical depth.
#' @return Numeric expected position.
#' @export
two_stream_mean_position_step1 <- function(z) {
  (1 - (z + 1) * exp(-z)) / (1 - exp(-z))
}

# ==============================================================================
# Validation: compare Monte Carlo to analytic results
# ==============================================================================

#' Validate two-stream simulation against analytic R and T
#'
#' Runs simulations over a range of optical depths and compares
#' Monte Carlo R and T to the analytic two-stream formulas.
#'
#' @param opticalDepths Numeric vector of optical depths to test.
#' @param g Numeric. Asymmetry parameter. Default 0.
#' @param Nphotons Integer. Photons per simulation. Default 10000.
#' @param plot Logical. Plot results. Default TRUE.
#' @param ... Additional arguments passed to \code{two_stream_simulate}.
#'
#' @return A data frame with columns: opticalDepth, R_mc, T_mc, R_analytic,
#'   T_analytic, R_error, T_error.
#' @export
two_stream_validate <- function(opticalDepths = c(0.5, 1, 2, 5, 10),
                                g             = 0.0,
                                Nphotons      = 10000L,
                                plot          = TRUE,
                                ...) {
  results <- lapply(opticalDepths, function(tau) {
    res <- two_stream_simulate(
      Nphotons     = Nphotons,
      opticalDepth = tau,
      ssa          = 1.0,
      asymmetry    = g,
      ...
    )
    data.frame(
      opticalDepth = tau,
      R_mc         = res$R,
      T_mc         = res$T,
      R_analytic   = two_stream_R(tau, g),
      T_analytic   = two_stream_T(tau, g)
    )
  })

  df <- do.call(rbind, results)
  df$R_error <- df$R_mc - df$R_analytic
  df$T_error <- df$T_mc - df$T_analytic
  rownames(df) <- NULL

  if (plot) {
    old_par <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    on.exit(par(old_par))

    # R comparison
    plot(df$opticalDepth, df$R_analytic, type = "l", col = "blue",
         lwd = 2, xlab = "Optical depth", ylab = "R",
         main = sprintf("Reflectance (g = %.2f)", g),
         ylim = range(c(df$R_mc, df$R_analytic)))
    points(df$opticalDepth, df$R_mc, col = "blue", pch = 16)
    legend("topright", legend = c("Analytic", "MC"),
           col = "blue", lty = c(1, NA), pch = c(NA, 16))

    # T comparison
    plot(df$opticalDepth, df$T_analytic, type = "l", col = "red",
         lwd = 2, xlab = "Optical depth", ylab = "T",
         main = sprintf("Transmittance (g = %.2f)", g),
         ylim = range(c(df$T_mc, df$T_analytic)))
    points(df$opticalDepth, df$T_mc, col = "red", pch = 16)
    legend("topright", legend = c("Analytic", "MC"),
           col = "red", lty = c(1, NA), pch = c(NA, 16))
  }

  df
}

# ==============================================================================
# Path length distribution analysis
# ==============================================================================

#' Fit Gamma distribution to path lengths at a given step count
#'
#' Extracts path lengths for photons that were reflected or transmitted
#' at exactly \code{n} steps and fits a Gamma distribution to them.
#' For reflected photons the path lengths should approach Gamma(n, 1)
#' as optical depth increases (as shown in the paper).
#'
#' @param result A \code{two_stream_result} object.
#' @param n Integer. Step count to subset on.
#' @param type Character. "reflected" or "transmitted".
#' @return A list with components:
#'   \describe{
#'     \item{\code{shape}}{Fitted Gamma shape parameter}
#'     \item{\code{rate}}{Fitted Gamma rate parameter}
#'     \item{\code{n_photons}}{Number of photons used for fitting}
#'     \item{\code{theoretical_shape}}{Theoretical shape = n}
#'     \item{\code{distances}}{Raw path length values}
#'   }
#' @export
fit_path_length_gamma <- function(result, n, type = "reflected") {
  if (!inherits(result, "two_stream_result"))
    stop("'result' must be a two_stream_result object.")

  type <- match.arg(type, c("reflected", "transmitted"))

  if (type == "reflected") {
    idx <- which(result$displacements < 0 & result$nSteps == n)
    dists <- result$distances[idx]
  } else {
    idx  <- which(result$displacements >= result$input$opticalDepth &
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

  # Method of moments: shape = mean^2 / var, rate = mean / var
  m <- mean(dists)
  v <- var(dists)
  shape_mom <- m^2 / v
  rate_mom  <- m / v

  # Refine with MLE if MASS is available
  if (requireNamespace("MASS", quietly = TRUE)) {
    fit <- tryCatch(
      MASS::fitdistr(dists, "gamma"),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      shape_mle <- fit$estimate["shape"]
      rate_mle  <- fit$estimate["rate"]
      return(list(shape = shape_mle, rate = rate_mle,
                  n_photons = length(dists), theoretical_shape = n,
                  distances = dists))
    }
  }

  list(shape = shape_mom, rate = rate_mom,
       n_photons = length(dists), theoretical_shape = n,
       distances = dists)
}

#' Compare empirical path length CDF to Gamma(n,1) reference
#'
#' Computes the Kolmogorov-Smirnov sup-norm distance between the
#' empirical CDF of reflected photon path lengths at step n and
#' the Gamma(n, 1) CDF. Reproduces the analysis in Figure B.0.1
#' of the paper.
#'
#' @param result A \code{two_stream_result} object.
#' @param n_max Integer. Maximum step count to examine. Default 5.
#' @param plot Logical. Plot CDF comparisons. Default TRUE.
#'
#' @return A data frame with columns: n, ks_stat, n_photons.
#' @export
compare_gamma_cdfs <- function(result, n_max = 5, plot = TRUE) {

  rows <- lapply(seq_len(n_max), function(n) {
    idx   <- which(result$displacements < 0 & result$nSteps == n)
    dists <- result$distances[idx]
    if (length(dists) < 5) {
      return(data.frame(n = n, ks_stat = NA_real_,
                        n_photons = length(dists)))
    }
    ks <- ks.test(dists, "pgamma", shape = n, rate = 1)
    data.frame(n = n, ks_stat = ks$statistic, n_photons = length(dists))
  })

  df <- do.call(rbind, rows)
  rownames(df) <- NULL

  if (plot && any(!is.na(df$ks_stat))) {
    valid_n <- df$n[!is.na(df$ks_stat)]
    n_plots <- length(valid_n)
    nc <- min(n_plots, 3)
    nr <- ceiling(n_plots / nc)
    old_par <- par(mfrow = c(nr, nc), mar = c(4, 4, 3, 1))
    on.exit(par(old_par))

    for (n in valid_n) {
      idx   <- which(result$displacements < 0 & result$nSteps == n)
      dists <- result$distances[idx]
      x_max <- max(dists) * 1.1
      x_seq <- seq(0, x_max, length.out = 500)

      plot(ecdf(dists), main = sprintf("Step n=%d  (z=%.1f)",
                                       n, result$input$opticalDepth),
           xlab = "Path length (mean free paths)",
           ylab = "CDF", col = "steelblue", lwd = 1.5)
      lines(x_seq, pgamma(x_seq, shape = n, rate = 1),
            col = "red", lwd = 2, lty = 2)
      legend("bottomright",
             legend = c(sprintf("Empirical (n=%d)", n),
                        sprintf("Gamma(%d,1)", n)),
             col = c("steelblue", "red"), lty = c(1, 2), lwd = c(1.5, 2),
             cex = 0.8)
    }
  }

  df
}

#' Compare path length CDF to analytic formula for step 2 (Eq. 2.2.8)
#'
#' Verifies the analytic result for reflected photon path length
#' distribution at step 2 against simulation.
#'
#' @param result A \code{two_stream_result} object from a simulation
#'   with \code{asymmetry = 0} (required for the analytic formula).
#' @return Invisibly returns a list with empirical and theoretical CDF
#'   values.
#' @export
validate_step2_cdf <- function(result) {
  if (abs(result$input$asymmetry) > 0.01)
    warning("Analytic formula is for g=0 only. Results may not match.")

  z     <- result$input$opticalDepth
  idx   <- which(result$displacements < 0 & result$nSteps == 2)
  dists <- result$distances[idx]

  if (length(dists) < 10) {
    warning("Too few photons reflected at step 2 for meaningful comparison.")
    return(invisible(NULL))
  }

  x_max <- max(dists) * 1.1
  x_seq <- seq(0, x_max, length.out = 500)

  cdf_emp <- ecdf(dists)
  cdf_th  <- two_stream_refl_cdf_step2(x_seq, z)

  ks_stat <- max(abs(cdf_emp(x_seq) - cdf_th))

  old_par <- par(mar = c(4, 4, 3, 1))
  on.exit(par(old_par))

  plot(x_seq, cdf_th, type = "l", col = "red", lwd = 2,
       xlab = "Path length (mean free paths)",
       ylab = "CDF",
       main = sprintf("Step 2 reflected CDF  (z=%.1f, g=0)", z))
  lines(x_seq, cdf_emp(x_seq), col = "steelblue", lwd = 1.5)
  legend("bottomright",
         legend = c("Analytic (Eq. 2.2.8)", "Empirical"),
         col = c("red", "steelblue"), lwd = c(2, 1.5))
  mtext(sprintf("KS stat = %.4f", ks_stat), side = 3, line = 0.2,
        cex = 0.85)

  invisible(list(x = x_seq, empirical = cdf_emp(x_seq),
                 theoretical = cdf_th, ks_stat = ks_stat))
}

# ==============================================================================
# Irradiance profile plotting
# ==============================================================================

#' Plot irradiance profile
#'
#' Plots the upward and downward irradiance as a function of optical depth,
#' for comparison with Bohren and Clothiaux Figure 6.10.
#'
#' @param result A \code{two_stream_result} object.
#' @param normalize Logical. Normalize by top-of-layer downward flux.
#'   Default TRUE.
#' @export
plot_irradiance <- function(result, normalize = TRUE) {
  bins   <- result$bins
  FDown  <- result$FDwnUp[1, ]
  FUp    <- result$FDwnUp[2, ]

  if (normalize) {
    scale  <- FDown[1]
    if (scale > 0) {
      FDown <- FDown / scale
      FUp   <- FUp   / scale
    }
    ylab <- "Normalized irradiance"
  } else {
    ylab <- "Irradiance (photon fraction)"
  }

  y_range <- range(c(FDown, FUp), na.rm = TRUE)

  plot(FDown, bins, type = "l", col = "blue", lwd = 2,
       xlim = y_range,
       ylim = rev(range(bins)),
       xlab = ylab, ylab = "Optical depth",
       main = sprintf("Irradiance profile (z=%.1f, g=%.2f, ssa=%.2f)",
                      result$input$opticalDepth,
                      result$input$asymmetry,
                      result$input$ssa))
  lines(FUp, bins, col = "red", lwd = 2, lty = 2)
  legend("bottomright",
         legend = c("Downward", "Upward"),
         col    = c("blue", "red"),
         lty    = c(1, 2), lwd = 2)
}
