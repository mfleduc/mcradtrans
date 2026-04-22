// TwoStreamSimulate.cpp
// Rcpp implementation of the two-stream Monte Carlo radiative transfer model
// Translated from MATLAB TwoStreamSimulate.m
//
// In the two-stream model photons move only in the +z (downward) or -z
// (upward) direction. At each scattering event the photon either continues
// in the same direction or reverses, with probabilities determined by the
// asymmetry parameter g:
//   P(forward) = (1 + g) / 2
//   P(backward) = (1 - g) / 2
//
// For the isotropic case (g = 0) forward and backward are equally likely.
//
// Step sizes are exponentially distributed with mean mfp (mean free path).
//
// Outputs include R, T, A coefficients plus per-photon path lengths,
// displacements, and step counts for path length distribution analysis,
// and a two-row irradiance bin counter (down, up) as a function of
// optical depth.
//
// Usage from R:
//   library(Rcpp)
//   sourceCpp("TwoStreamSimulate.cpp")
//   result <- TwoStreamSimulate(list(
//     Nphotons     = 10000L,
//     opticalDepth = 2.0,
//     mfp          = 1.0,
//     ssa          = 0.9,
//     asymmetry    = 0.0,
//     nBins        = 100L
//   ))

// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

//' @title Two-Stream Monte Carlo Radiative Transfer Simulation
//'@description
//' Simulates photon transport in a plane-parallel layer using the
//' two-stream approximation, where photons move only in the vertical
//' (±z) direction. Computes reflection, transmission, and absorption
//' coefficients, along with per-photon path lengths, displacements,
//' and step counts for path length distribution analysis, and an
//' irradiance profile (downward and upward flux as a function of
//' optical depth).
//'
//'@param input A named list with the following fields:
//'   \describe{
//'     \item{Nphotons}{Number of photons to simulate (integer)}
//'     \item{opticalDepth}{Total optical depth of the layer (double)}
//'     \item{mfp}{Mean free path (double, default 1.0)}
//'     \item{ssa}{Single scattering albedo in [0, 1] (double)}
//'     \item{asymmetry}{Henyey-Greenstein asymmetry parameter g in
//'       (-1, 1). Controls forward/backward scattering probability:
//'       P(forward) = (1+g)/2 (double)}
//'     \item{nBins}{Number of optical depth bins for irradiance profile
//'       (integer, default 100)}
//'   }
//'@return A named list with fields:
//'   \describe{
//'     \item{RTA}{Numeric vector c(R, T, A)}
//'     \item{FDwnUp}{Matrix with 2 rows (downward, upward) and nBins
//'       columns giving the normalized irradiance profile}
//'     \item{bins}{Numeric vector of bin centers for FDwnUp}
//'     \item{distances}{Numeric vector of total path length per photon
//'       (zero for absorbed photons that did not exit)}
//'     \item{displacements}{Numeric vector of final vertical position
//'       per photon (negative = reflected, positive >= opticalDepth
//'       = transmitted)}
//'     \item{nSteps}{Integer vector of number of steps per photon}
//'     \item{nPhotonsRemoved}{Number of photons exceeding maxSteps}
//'     \item{errCode}{0 on success}
//'   }
//'@export
// [[Rcpp::export]]
 List TwoStreamSimulate(List input) {

   // --- Parse inputs ---
   int    Nphotons  = as<int>(input["Nphotons"]);
   double optDepth  = as<double>(input["opticalDepth"]);
   double mfp       = input.containsElementNamed("mfp") ?
   as<double>(input["mfp"]) : 1.0;
   double ssa       = as<double>(input["ssa"]);
   double g         = as<double>(input["asymmetry"]);
   int    nBins     = input.containsElementNamed("nBins") ?
   as<int>(input["nBins"]) : 100;

   // Forward scattering probability: P(continue in same direction)
   double pForward = (1.0 + g) / 2.0;

   // Maximum steps per photon
   int maxSteps = std::max(10, (int)std::ceil(1e2 * optDepth));

   // Irradiance bin edges and counter
   // bins are optical depth positions from 0 to optDepth
   NumericVector bins(nBins);
   for (int i = 0; i < nBins; i++) {
     bins[i] = optDepth * (i + 0.5) / nBins;  // bin centers
   }
   // bin edges for counting
   NumericVector binEdges(nBins + 1);
   for (int i = 0; i <= nBins; i++) {
     binEdges[i] = optDepth * (double)i / nBins;
   }

   // Irradiance counter: row 0 = downward, row 1 = upward
   NumericMatrix binCounter(2, nBins);
   std::fill(binCounter.begin(), binCounter.end(), 0.0);

   // Per-photon output arrays
   NumericVector travelDists(Nphotons, 0.0);
   NumericVector travelDisps(Nphotons, 0.0);
   IntegerVector nStepsVec(Nphotons, 0);

   // Counters
   int R_count  = 0;
   int T_count  = 0;
   int A_count  = 0;
   int nRemoved = 0;

   // Pre-allocate per-photon random vectors
   NumericVector u_steps(maxSteps + 2);
   NumericVector u_scatter(maxSteps + 2);
   NumericVector u_abs(maxSteps + 2);

   // ------------------------------------------------------------
   // Photon loop
   // ------------------------------------------------------------
   for (int ph = 0; ph < Nphotons; ph++) {

     // Draw all random numbers upfront for this photon
     u_steps   = runif(maxSteps + 2);
     u_scatter = runif(maxSteps + 2);
     u_abs     = runif(maxSteps + 2);

     // --- Initial step ---
     // Photon enters from the top moving downward (+z direction)
     // direction: +1 = downward, -1 = upward
     int    direction = 1;
     double tauZ      = 0.0;

     // First step size
     double step0 = -mfp * std::log(std::max(u_steps[0], 1e-300));
     tauZ         = step0;

     // Update irradiance bin counter for initial downward step
     // Find bins crossed by the step from 0 to tauZ
     for (int b = 0; b < nBins; b++) {
       if (binEdges[b] < tauZ && binEdges[b + 1] > 0.0) {
         binCounter(0, b) += 1.0;  // downward
       }
     }

     double totalDist = step0;
     bool   absFlag   = false;
     int    cnt       = 0;

     // ------------------------------------------------------------
     // Step loop
     // ------------------------------------------------------------
     while (!absFlag && tauZ > 0.0 && tauZ < optDepth && cnt < maxSteps) {

       cnt++;

       if (u_abs[cnt] <= ssa) {
         // --- Scattering event ---
         // Determine new direction
         double tauZ_old = tauZ;
         int    dir_old  = direction;

         if (u_scatter[cnt] <= pForward) {
           // Continue in same direction (no change)
         } else {
           // Reverse direction
           direction = -direction;
         }

         // Draw next step size
         double step = -mfp * std::log(std::max(u_steps[cnt + 1], 1e-300));
         totalDist  += step;

         // Update position
         double tauZ_new = tauZ + direction * step;

         // Update irradiance bin counter
         // Determine which bins are crossed by this step
         double tauMin = std::min(tauZ_old, tauZ_new);
         double tauMax = std::max(tauZ_old, tauZ_new);
         int    dirRow = (direction > 0) ? 0 : 1;  // 0=down, 1=up

         for (int b = 0; b < nBins; b++) {
           if (binEdges[b] < tauMax && binEdges[b + 1] > tauMin) {
             binCounter(dirRow, b) += 1.0;
           }
         }

         tauZ = tauZ_new;

       } else {
         // --- Absorption event ---
         absFlag = true;
       }
     } // end step loop

     // --- Tally photon fate ---
     travelDists[ph] = totalDist;
     travelDisps[ph] = tauZ;
     nStepsVec[ph]   = cnt + 1;  // +1 for initial step

     if (absFlag) {
       A_count++;
     } else if (tauZ < 0.0) {
       R_count++;
     } else if (tauZ >= optDepth) {
       T_count++;
     } else {
       nRemoved++;
       travelDists[ph] = 0.0;
       travelDisps[ph] = 0.0;
       nStepsVec[ph]   = 0;
     }

   } // end photon loop

   // --- Normalize ---
   int    nEffective = Nphotons - nRemoved;
   double R_out = 0.0, T_out = 0.0, A_out = 0.0;
   if (nEffective > 0) {
     R_out = (double)R_count / nEffective;
     T_out = (double)T_count / nEffective;
     A_out = (double)A_count / nEffective;
   }

   // Normalize irradiance by total photon count
   NumericMatrix FDwnUp(2, nBins);
   for (int i = 0; i < 2; i++) {
     for (int b = 0; b < nBins; b++) {
       FDwnUp(i, b) = binCounter(i, b) / Nphotons;
     }
   }

   return List::create(
     Named("RTA")             = NumericVector::create(R_out, T_out, A_out),
     Named("FDwnUp")          = FDwnUp,
     Named("bins")            = bins,
     Named("distances")       = travelDists,
     Named("displacements")   = travelDisps,
     Named("nSteps")          = nStepsVec,
     Named("nPhotonsRemoved") = nRemoved,
     Named("errCode")         = 0
   );
 }
